# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Writes cad_contact_cases.json, the CAD contact corpus (contract version 17 section 11, draft of
claude/cad17-contact-contract-2 00c4f3f793), from cad_contact_oracle.py.

    python tests/simcase/cad_contact_values.py           # rewrite the corpus
    python tests/simcase/cad_contact_values.py --check   # exit 1 if the file differs from what this writes

Every number in the corpus comes from here; test_cad_contact_corpus.py recomputes them. The fixtures are the stage 6b
and stage 4 documents (cad_structure_cases.json, cad_analysis_cases.json) with other dimensions; each was replayed by
the CAD worker before registration and its contact reported (section 11.2). Registered before the solve: nothing here
runs a solver of the product."""
import copy
import json
import math
import sys
from pathlib import Path

import cad_contact_oracle as O

HERE = Path(__file__).parent
OUT = HERE / "cad_contact_cases.json"
STRUCTURE = json.loads((HERE / "cad_structure_cases.json").read_text(encoding="utf-8"))["fixtures"]
ANALYSIS = json.loads((HERE / "cad_analysis_cases.json").read_text(encoding="utf-8"))["fixtures"]

#: CT6's order 2 reference at h/2, stored: solving it takes over an hour (228,237 unknowns), so the runner reads it
#: and solves only the reference on the run's own mesh; OPENPHYSICS_CONTACT_SOLVE_HALF=1 solves it again and compares
CT6_HALF_O2 = {
    "max_gap_mm": 5.051463e-4,
    "mesh": "the run's model meshed by the server at h 1 mm (half of 2 mm): 47,040 tetrahedra, 228,237 unknowns at "
            "order 2",
    "how": "cad_contact_reference.solve_by_bodies (the independent code, each body by CG with AMG, GMRES on the "
           "contact rows), GMRES residual 7.6e-11",
    "measured": "2027-01-01, server 77eb876a0f and its worker",
    "solve_again": "OPENPHYSICS_CONTACT_SOLVE_HALF=1: the runner solves it and compares it with this value (1e-6)",
}

def _rect_points(pre, x0, y0, w, h):
    s = min(1.0, w / 10, h / 10)
    return {pre + "a": [x0 + 0.4 * s, y0 - 0.2 * s], pre + "b": [x0 + w + 0.7 * s, y0 + 0.9 * s],
            pre + "c": [x0 + w - 0.6 * s, y0 + h + 0.3 * s], pre + "d": [x0 - 0.5 * s, y0 + h - 0.8 * s]}


def stacked(lower, upper, x0=0.0, y0=0.0):
    """body3 (``lower`` = (width x, height y, depth z)) with body7 (``upper``) on its top face, its corner at (x0, y0)."""
    doc = copy.deepcopy(STRUCTURE["stacked_bond"])
    for c in doc["commands"]:
        if c["op"] == "sketch":
            pre = "r-" if c["id"] == "sketch5" else ""
            w, h = (upper if pre else lower)[:2]
            new = {pre + "width": w, pre + "height": h, "r-x0": x0, "r-y0": y0}
            for k in c["constraints"]:
                if k["id"] in new:
                    k["value"] = new[k["id"]]
            pts = _rect_points(pre, x0 if pre else 0.0, y0 if pre else 0.0, w, h)
            for p in c["points"]:
                p["xy"] = pts[p["id"]]
        if c["op"] == "extrude":
            c["depth"] = (lower if c["body"] == "body3" else upper)[2]
    return doc


def _rect_sketch(sid, plane, pre, x0, y0, w, h):
    pts = _rect_points(pre, x0, y0, w, h)
    names = ["bottom", "right", "top", "left"]
    ends = [("a", "b"), ("b", "c"), ("c", "d"), ("d", "a")]
    cons = [{"id": pre + "x0", "kind": "coordinate", "point": pre + "a", "axis": "x", "value": x0},
            {"id": pre + "y0", "kind": "coordinate", "point": pre + "a", "axis": "y", "value": y0}]
    cons += [{"id": f"{pre}align-{n}", "kind": "horizontal" if n in ("bottom", "top") else "vertical", "line": pre + n}
             for n in names]
    cons += [{"id": pre + "width", "kind": "length", "line": pre + "bottom", "value": w},
             {"id": pre + "height", "kind": "length", "line": pre + "right", "value": h}]
    return {"op": "sketch", "id": sid, "plane": plane, "points": [{"id": k, "xy": v} for k, v in pts.items()],
            "lines": [{"id": pre + n, "start": pre + s, "end": pre + e} for n, (s, e) in zip(names, ends)],
            "arcs": [], "circles": [], "constraints": cons}


def tee_on_plate(plate, stem, cap, boss, boss_centre_x):
    """A plate (body3) with a T on it (body7): a stem standing on the plate, a wider cap on the stem and a small boss on
    the cap, its centre at (``boss_centre_x``, the plate's middle in y). Sizes (w along x, h along y, d along z) in mm;
    the stem and the cap are centred on the plate. The stem's and the cap's sides in y are coplanar, so the kernel
    merges them into faces without a sketch name; no condition is put on those."""
    sx, sy = (plate[0] - stem[0]) / 2, (plate[1] - stem[1]) / 2
    doc = stacked(plate, stem, x0=sx, y0=sy)
    cx, cy = (plate[0] - cap[0]) / 2, (plate[1] - cap[1]) / 2
    doc["workplanes"] += [{"id": "wp8", "on_face": "body7/extrude6/sketch5/end", "offset": 0},
                          {"id": "wp11", "on_face": "body7/extrude10/sketch9/end", "offset": 0}]
    doc["commands"] += [
        _rect_sketch("sketch9", "wp8", "c-", cx, cy, cap[0], cap[1]),
        {"op": "extrude", "id": "extrude10", "sketch": "sketch9", "body": "body7", "operation": "join", "depth": cap[2],
         "flip": False},
        _rect_sketch("sketch12", "wp11", "s-", boss_centre_x - boss[0] / 2, plate[1] / 2 - boss[1] / 2, boss[0],
                     boss[1]),
        {"op": "extrude", "id": "extrude13", "sketch": "sketch12", "body": "body7", "operation": "join", "depth": boss[2],
         "flip": False}]
    doc["next_id"] = 14
    return doc


def box(width, height, depth):
    """The stage 6b one-body document (beam) with its sketch dimensions and extrude depth set (mm)."""
    doc = copy.deepcopy(STRUCTURE["beam"])
    sketch, extrude = doc["commands"]
    for c in sketch["constraints"]:
        if c["id"] in ("width", "height"):
            c["value"] = width if c["id"] == "width" else height
    pts = _rect_points("", 0.0, 0.0, width, height)
    for q in sketch["points"]:
        q["xy"] = pts[q["id"]]
    extrude["depth"] = depth
    return doc


def boxes(first, others):
    """A box (body3, ``first`` = (w, h, d) from the origin) and more boxes, each a new body standing on a face of an
    earlier one: ``others`` = [(body, on_face, x0, y0, (w, h, d)), ...], the sketch on a workplane on ``on_face``, its
    corner at (x0, y0) in that workplane (which, on a top face, is the model's x and y)."""
    doc = stacked(first, (1, 1, 1))
    doc["commands"] = doc["commands"][:2]                 # keep body3 alone
    doc["workplanes"] = []
    n = 4
    for k, (body, on_face, x0, y0, size) in enumerate(others):
        wp, sk, ex = f"wp{n}", f"sketch{n + 1}", f"extrude{n + 2}"
        doc["workplanes"].append({"id": wp, "on_face": on_face, "offset": 0})
        doc["commands"] += [_rect_sketch(sk, wp, f"{'bcdefghij'[k]}-", x0, y0, size[0], size[1]),
                            {"op": "extrude", "id": ex, "sketch": sk, "body": body, "operation": "new",
                             "depth": size[2], "flip": False}]
        n += 4
    doc["next_id"] = n
    return doc


def part(doc):
    """A one-part document as an assembly's part definition (version 13): its next_id, files, workplanes and
    commands."""
    return {"next_id": doc["next_id"], "files": [], "workplanes": doc["workplanes"], "commands": doc["commands"]}


def walls(both):
    """A floor 30 x 10 x 5 mm (body3) with a wall 5 x 10 x 10 mm standing on it at x = 0 to 5 (body8), a block
    20 x 10 x 10 mm beside it at x = 5 to 25 (body12) and, if ``both``, a second wall at x = 25 to 30 (body16): the
    block fits between the walls, its faces coincident with theirs and with the floor."""
    top = face("end")
    others = [("body8", top, 0, 0, (5, 10, 10)), ("body12", top, 5, 0, (20, 10, 10))]
    return boxes((30, 10, 5), others + ([("body16", top, 25, 0, (5, 10, 10))] if both else []))


def core_in_tube(core_radius, outer_radius, length, angle=90):
    """A solid cylinder (body3, radius a) in a tube (body6, a to b), both revolved about y by ``angle`` from the
    concentric document of cad_analysis_cases.json; the axis along y, ``length`` long."""
    doc = copy.deepcopy(ANALYSIS["concentric"])
    for c in doc["commands"]:
        if c["op"] == "sketch":
            pre = "e-" if c["id"] == "sketch4" else ""
            x0, w = (core_radius, outer_radius - core_radius) if pre else (0.0, core_radius)
            new = {pre + "x0": x0, pre + "y0": 0.0, pre + ("width" if pre else "thickness"): w, pre + "height": length}
            for k in c["constraints"]:
                if k["id"] in new:
                    k["value"] = new[k["id"]]
            s = 1.0
            pts = {pre + "a": [x0 + 0.4 * s, -0.2 * s], pre + "b": [x0 + w + 0.7 * s, 0.9 * s],
                   pre + "c": [x0 + w - 0.6 * s, length + 0.3 * s], pre + "d": [x0 - 0.5 * s if pre else x0 + 0.5, length - 0.8 * s]}
            for p in c["points"]:
                p["xy"] = pts[p["id"]]
        if c["op"] == "revolve":
            c["angle"] = angle
    return doc


def _poly(sid, pre, pts, names=None):
    """A closed polygon sketch in XY, each point fixed by its two coordinates; its lines are <pre>e0, <pre>e1, ...
    (or <pre> + names[i]) from point i to point i + 1."""
    n = len(pts)
    names = names or [f"e{i}" for i in range(n)]
    cons = []
    for i, (x, y) in enumerate(pts):
        cons += [{"id": f"{pre}x{i}", "kind": "coordinate", "point": f"{pre}p{i}", "axis": "x", "value": x},
                 {"id": f"{pre}y{i}", "kind": "coordinate", "point": f"{pre}p{i}", "axis": "y", "value": y}]
    return {"op": "sketch", "id": sid, "plane": "XY",
            "points": [{"id": f"{pre}p{i}", "xy": [x + 0.1, y - 0.1]} for i, (x, y) in enumerate(pts)],
            "lines": [{"id": pre + names[i], "start": f"{pre}p{i}", "end": f"{pre}p{(i + 1) % n}"} for i in range(n)],
            "arcs": [], "circles": [], "constraints": cons}


def cone_ring(r2):
    """The review's cone (2027-01-01): core_in_tube's two sketches as (0, 0), (10, 0), (r2, 2), (0, 2) (body3: lines
    bottom, outer, top, inner) and (10, 0), (20, 0), (20, 2), (r2, 2) (body6: e-bottom, e-right, e-top, e-left),
    revolved 10 degrees about y: the slanted faces, a cone, touch."""
    def rev(rid, sid, body):
        return {"op": "revolve", "id": rid, "sketch": sid, "body": body, "operation": "new", "axis": "y",
                "angle": 10, "flip": False}
    return {"format": "openphysics-cad", "version": 5, "name": "Cone ring", "unit": "mm", "next_id": 7,
            "workplanes": [],
            "commands": [_poly("sketch1", "", [(0, 0), (10, 0), (r2, 2), (0, 2)], ["bottom", "outer", "top", "inner"]),
                         rev("revolve2", "sketch1", "body3"),
                         _poly("sketch4", "e-", [(10, 0), (20, 0), (20, 2), (r2, 2)],
                               ["bottom", "right", "top", "left"]),
                         rev("revolve5", "sketch4", "body6")],
            "conditions": []}


def revolved(outer, inner, angle=90):
    """A cup (body3, the profile ``outer`` in (r, y) revolved about y by ``angle`` degrees) and the part seated in
    it (body6, ``inner``): the revolution starts on the plane z = 0 and ends on the plane at ``angle`` from it (x = 0
    at 90 degrees)."""
    def rev(rid, sid, body):
        return {"op": "revolve", "id": rid, "sketch": sid, "body": body, "operation": "new", "axis": "y",
                "angle": angle, "flip": False}
    return {"format": "openphysics-cad", "version": 5, "name": "Seated parts", "unit": "mm", "next_id": 7,
            "workplanes": [], "commands": [_poly("sketch1", "", outer), rev("revolve2", "sketch1", "body3"),
                                           _poly("sketch4", "q-", inner), rev("revolve5", "sketch4", "body6")],
            "conditions": []}


def arc_pair(radius, width_mm, height=10.0, thick=3.0):
    """A thin arc seat (body3: r from radius - thick to radius, y 0 to height) and the arc piece resting on it (body6:
    r from radius to radius + thick, stepped so that its outer face, r = radius + thick, spans only y 0 to 3 mm),
    both revolved about y by the angle whose arc at ``radius`` is ``width_mm``: the two touch on the cylinder of
    ``radius``."""
    angle = math.degrees(width_mm / radius)
    seat = [(radius - thick, 0), (radius, 0), (radius, height), (radius - thick, height)]
    piece = [(radius, 0), (radius + thick, 0), (radius + thick, 3), (radius + thick / 3, 3),
             (radius + thick / 3, height), (radius, height)]
    return revolved(seat, piece, angle=angle)


def _arc_sketch(sid, pre, pts, arc):
    """A polygon sketch as _poly with one of its sides an arc: ``arc`` = (i, centre): the side from point i to point
    i + 1 is the arc about ``centre`` (its start the lower-angle end)."""
    doc = _poly(sid, pre, pts)
    i, centre, start, end = arc
    n = len(pts)
    doc["lines"] = [ln for ln in doc["lines"] if ln["id"] != f"{pre}e{i}"]
    doc["points"].append({"id": f"{pre}o", "xy": [centre[0] + 0.1, centre[1] - 0.1]})
    # the arc's two ends fix its centre up to the side; its x fixes that (its y would be redundant)
    doc["constraints"] += [{"id": f"{pre}ox", "kind": "coordinate", "point": f"{pre}o", "axis": "x", "value": centre[0]}]
    doc["arcs"] = [{"id": f"{pre}e{i}", "center": f"{pre}o", "start": f"{pre}p{start}", "end": f"{pre}p{end}"}]
    assert n > 2
    return doc


def _arcs_sketch(sid, pre, pts, arcs):
    """A polygon sketch as _poly with some of its sides arcs: ``arcs`` = [(i, centre, start, end), ...]: the side from
    point i to point i + 1 is the arc about ``centre`` from point ``start`` to point ``end`` counter-clockwise, its
    centre fixed by its x alone (its two ends fix the rest)."""
    doc = _poly(sid, pre, pts)
    gone = {f"{pre}e{i}" for i, *_ in arcs}
    doc["lines"] = [ln for ln in doc["lines"] if ln["id"] not in gone]
    doc["arcs"] = []
    for i, centre, start, end in arcs:
        doc["points"].append({"id": f"{pre}o{i}", "xy": [centre[0] + 0.1, centre[1] - 0.1]})
        doc["constraints"].append({"id": f"{pre}ox{i}", "kind": "coordinate", "point": f"{pre}o{i}", "axis": "x",
                                   "value": centre[0]})
        doc["arcs"].append({"id": f"{pre}e{i}", "center": f"{pre}o{i}", "start": f"{pre}p{start}",
                            "end": f"{pre}p{end}"})
    return doc


def extruded_pair(lower, upper, depth, lower_flip=False, arcs=((), ())):
    """Two bodies from polygon sketches on XY extruded along z by ``depth`` mm: body3 (``lower``, sketch1, lines e0,
    e1, ...; extruded toward -z if ``lower_flip``) and body6 (``upper``, sketch4, lines q-e0, ...); ``arcs`` the arc
    sides of each, as _arcs_sketch takes them."""
    def sk(sid, pre, pts, a):
        return _arcs_sketch(sid, pre, pts, list(a)) if a else _poly(sid, pre, pts)
    return {"format": "openphysics-cad", "version": 5, "name": "Extruded pair", "unit": "mm", "next_id": 7,
            "workplanes": [],
            "commands": [sk("sketch1", "", lower, arcs[0]),
                         {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new",
                          "depth": depth[0], "flip": lower_flip},
                         sk("sketch4", "q-", upper, arcs[1]),
                         {"op": "extrude", "id": "extrude5", "sketch": "sketch4", "body": "body6", "operation": "new",
                          "depth": depth[1], "flip": False}],
            "conditions": []}


def tilted_pair(angle_deg, width=10.0, depth=5.0, base=5.0):
    """Two blocks meeting on a plane tilted by ``angle_deg`` about z (in x, rising with x): body3 below the line
    y = base + x tan(angle) for x in 0 to ``width``, body6 above it to 5 mm over its highest point, both ``depth`` deep
    along z. Lines: body3 e0 bottom, e1 right (x = width), e2 the slope, e3 left; body6 q-e0 the slope, q-e1 right,
    q-e2 top, q-e3 left."""
    rise = base + width * math.tan(math.radians(angle_deg))
    top = rise + 5.0
    return extruded_pair([(0, 0), (width, 0), (width, rise), (0, base)],
                         [(0, base), (width, rise), (width, top), (0, top)], (depth, depth))


def vee_pair(angle_deg, half=10.0, depth=5.0, base=5.0):
    """A wedge (body6) in a V-groove (body3), its two faces at ``angle_deg`` from the horizontal, symmetric about
    x = ``half``: body3 e0 bottom, e1 right, e2 and e3 the groove, e4 left; body6 q-e0 and q-e1 the wedge's faces,
    q-e2 right, q-e3 top (horizontal, 2 ``half`` wide), q-e4 left."""
    rise = base + half * math.tan(math.radians(angle_deg))
    top = rise + 5.0
    return extruded_pair([(0, 0), (2 * half, 0), (2 * half, rise), (half, base), (0, rise)],
                         [(0, rise), (half, base), (2 * half, rise), (2 * half, top), (0, top)], (depth, depth))


def filleted_pin(fillet=0.2, radius=10.0, floor=5.0, depth=10.0, above=5.0, outer=15.0):
    """A pin of radius ``radius`` in a blind hole ``depth`` deep (y ``floor`` to ``floor`` + ``depth``), the hole's
    bottom corner and the pin's rounded by ``fillet`` so that the two coincide on a torus strip: body3 (r 0 to
    ``outer``, y 0 to the hole's top, with the hole; e4 the fillet) and body6 (r 0 to ``radius``, up to ``above`` over
    the hole; q-e1 the fillet), revolved 90 degrees about y. The defaults are CT31's pin."""
    r, f, y0, top = radius, fillet, floor, floor + depth
    cup = [(0, 0), (outer, 0), (outer, top), (r, top), (r, y0 + f), (r - f, y0), (0, y0)]
    pin = [(0, y0), (r - f, y0), (r, y0 + f), (r, top + above), (0, top + above)]
    doc = revolved(cup, pin)
    doc["commands"][0] = _arcs_sketch("sketch1", "", cup, [(4, (r - f, y0 + f), 5, 4)])
    doc["commands"][2] = _arcs_sketch("sketch4", "q-", pin, [(1, (r - f, y0 + f), 1, 2)])
    return doc


def drill_point_pin():
    """A pin of radius 5 mm whose end is a drill point of half angle 59 degrees, seated in the matching conical hole of
    a block (body3: r 0 to 12, y -3 to the hole's rim at y = 5 / tan 59 deg; e3 the cone), the pin (body6) standing
    10 mm above the rim (q-e0 the cone, q-e1 its side, q-e2 its top), both revolved through 360 degrees about y."""
    rim = 5.0 / math.tan(math.radians(59.0))
    return revolved([(0, -3), (12, -3), (12, rim), (5, rim), (0, 0)], [(0, 0), (5, rim), (5, rim + 10), (0, rim + 10)],
                    angle=360)


def quarter_column():
    """A plate (body3, x and y 0 to 15 mm, z -5 to 0) with a quarter of a column of radius 10 mm standing on it
    (body6, z 0 to 10): body6 q-e0 on y = 0, q-e1 the round side, q-e2 on x = 0."""
    return extruded_pair([(0, 0), (15, 0), (15, 15), (0, 15)], [(0, 0), (10, 0), (0, 10)], (5, 10), lower_flip=True,
                         arcs=((), [(1, (0, 0), 1, 2)]))


def quarter_washer():
    """A plate (body3, x and y 0 to 12 mm, z -5 to 0) with a quarter of a washer, radii 3 and 10 mm, 2 mm thick on it
    (body6): q-e0 on y = 0, q-e1 the outer round side, q-e2 on x = 0, q-e3 the inner one."""
    return extruded_pair([(0, 0), (12, 0), (12, 12), (0, 12)], [(3, 0), (10, 0), (0, 10), (0, 3)], (5, 2),
                         lower_flip=True, arcs=((), [(1, (0, 0), 1, 2), (3, (0, 0), 0, 3)]))


def bridged_blocks():
    """A plate S (body3, 20 x 10 x 5 mm), two blocks on it side by side, P (body8, x 0 to 10) and Q (body12, x 10 to
    20), each 10 x 10 x 5 mm, and a bridge E (body16, x 5 to 15, 10 x 10 x 3 mm) on top across both."""
    return boxes((20, 10, 5), [("body8", face("end"), 0, 0, (10, 10, 5)), ("body12", face("end"), 10, 0, (10, 10, 5)),
                               ("body16", "body8/extrude6/sketch5/end", 5, 0, (10, 10, 3))])


def sphere_seat():
    """A spherical cap (body6: the part of the sphere of radius 10 mm about (0, 10) mm in (r, y) below y = 3.572 mm,
    its rim at 50 degrees from the pole) seated in a block (body3: r 0 to 12, y -3 to 3.572, with the cap's cavity),
    both revolved by 90 degrees about y: the two touch on the sphere."""
    s, c = math.sin(math.radians(50)), math.cos(math.radians(50))
    ax, ay = 10 * s, 10 - 10 * c
    seat = [(0, -3), (12, -3), (12, ay), (ax, ay), (0, 0)]           # e3 the arc from (ax, ay) down to the pole
    cap = [(0, 0), (ax, ay), (0, ay)]                                 # q-e0 the arc from the pole up to the rim
    doc = revolved(seat, cap)
    doc["commands"][0] = _arc_sketch("sketch1", "", seat, (3, (0, 10), 4, 3))
    doc["commands"][2] = _arc_sketch("sketch4", "q-", cap, (0, (0, 10), 0, 1))
    return doc

def _circles(sid, plane, pre, centres, r):
    pts, rims, cons = [], [], []
    for k, (x, y) in enumerate(centres):
        pts.append({"id": f"{pre}c{k}", "xy": [x + 0.2, y - 0.1]})
        rims.append({"id": f"{pre}rim{k}", "center": f"{pre}c{k}", "r": 0.9 * r})
        cons += [{"id": f"{pre}cx{k}", "kind": "coordinate", "point": f"{pre}c{k}", "axis": "x", "value": x},
                 {"id": f"{pre}cy{k}", "kind": "coordinate", "point": f"{pre}c{k}", "axis": "y", "value": y},
                 {"id": f"{pre}d{k}", "kind": "diameter", "curve": f"{pre}rim{k}", "value": 2 * r}]
    return {"op": "sketch", "id": sid, "plane": plane, "points": pts, "lines": [], "arcs": [], "circles": rims,
            "constraints": cons}


def two_pins():
    """A block 40 x 12 x 12 mm (body3) with two blind holes of radius 4 mm, 8 mm deep, at x = 10 and 30 mm (y = 6);
    a bar 40 x 12 x 6 mm (body10) 1 mm above the block (z 13 to 19) with two pins of radius 4 mm down into the holes
    to their bottoms (z = 4): the pins touch the holes' walls and bottoms only."""
    doc = box(40, 12, 12)
    doc["workplanes"] = [{"id": "wp4", "on_face": face("end"), "offset": 0},
                         {"id": "wp7", "on_face": face("end"), "offset": 1}]
    doc["commands"] += [
        _circles("sketch5", "wp4", "h-", [(10, 6), (30, 6)], 4),
        {"op": "extrude", "id": "extrude6", "sketch": "sketch5", "body": "body3", "operation": "cut", "depth": 8,
         "flip": True},
        _rect_sketch("sketch8", "wp7", "b-", 0, 0, 40, 12),
        {"op": "extrude", "id": "extrude9", "sketch": "sketch8", "body": "body10", "operation": "new", "depth": 6,
         "flip": False},
        _circles("sketch11", "wp7", "p-", [(10, 6), (30, 6)], 4),
        {"op": "extrude", "id": "extrude12", "sketch": "sketch11", "body": "body10", "operation": "join",
         "depth": 9, "flip": True}]
    doc["next_id"] = 13
    return doc


def gap_stack():
    """CT1's blocks with body7 1 mm above body3 (z 6 to 11): nothing touches."""
    doc = stacked((10, 10, 5), (10, 10, 5))
    doc["workplanes"][0]["offset"] = 1
    return doc


MATERIALS = {
    "steel": {"young_modulus": 200e9, "poisson_ratio": 0.3, "density": 7850.0},
    "steel_nu0": {"young_modulus": 200e9, "poisson_ratio": 0.0, "density": 7850.0},
    "aluminium_nu0": {"young_modulus": 70e9, "poisson_ratio": 0.0, "density": 2700.0},
    "aluminium": {"young_modulus": 70e9, "poisson_ratio": 0.33, "density": 2700.0},
}
# CT4 and CT5: the gates and the measurements behind them, made with the independent contact code before any code
# of the solve (studies/cad_contact_gate_measurements.py, 2027-01-01). Each gate is about three times what that code
# itself misses on the CAD worker's own mesh of the fixture at the case's size, for the engine's own contact method,
# and stays far from what the case tells apart (four times, sliding against bonded).
MEASURED = {
    "CT4": {
        "tip_tol": 0.02, "slip_tol": 0.02, "bonded_tol": 0.01, "ratio_tol": 0.02,
        "text": (
            "Two steel cantilevers 100 x 10 x 5 mm (E 200 GPa, nu 0.3), body7 on body3, in contact over their 1000 mm2; "
            "both clamped at x = 0 (side/left), 10 N down spread over body7's tip face; order 2 at h 2.5 mm. Beam "
            "theory for two beams that slide without friction: both take the same curvature, so each carries half the "
            "moment and the contact passes F / 2 at the tip; the tip deflection is F L^3 / (6 E I) = 0.0800 mm "
            "(I = 10 x 5^3 / 12 mm4 of one beam) and the faces slide at the free end by t times the slope there, "
            "F L^2 t / (4 E I) = 6.00 um (the master's u_x minus the slave's, negative). Bonded (no interface entry), "
            "the pair has 8 I and a quarter of the deflection, 0.0200 mm. Measured beforehand with the independent "
            "code: on the worker's own mesh of this fixture at h 2.5 mm the 3D tip is 0.58 % and the slip 0.49 % "
            "below beam theory, and on structured meshes refined to 80 x 4 x 2 and 40 x 8 x 4 elements per beam the "
            "difference settles near 0.5 % and 0.4 %: that is three-dimensional (the load reaches the lower beam as a "
            "strip near the tip, and the section is only twice as wide as deep), not discretization. Bonded, the 3D "
            "tip is 0.01 % from F L^3 / (24 E I), and the ratio of the two is 3.974. Gates: the tip and the slip "
            "within 2 %, the bonded tip within 1 %, the ratio within 2 % of 4."),
    },
    "CT5": {
        "q_tol_o1": 0.03, "u_tol_o1": 0.01, "q_tol_o2": 0.01, "u_tol_o2": 0.005, "vertex_tol_o2": 0.12,
        "text": (
            "A quarter of a solid aluminium cylinder (radius 10 mm; E 70 GPa, nu 0.33; body3) in a steel tube "
            "(10 to 20 mm; E 200 GPa, nu 0.3; body6), 10 mm long along y, both revolved by 90 degrees, their "
            "touching cylindrical faces in contact (the core the slave); the two cut planes and both ends held by "
            "symmetry (the ends make it plane strain), 10 MPa on the tube's outside; order 1 and order 2 at "
            "h 2.5 mm. Lame's compound cylinder in plane strain, the contact pressure q the unknown that makes the "
            "radial displacements equal at r = a: q = 7.5865 MPa (less than the 10 MPa outside: the core is "
            "softer), u_r(b) = -0.66642 um. Plane strain by the symmetry ends makes Lame exact for this part: there "
            "is no thin-wall or beam assumption to leave out. With the true normal of the CAD face (section 11.5), "
            "what a solve misses is its discretization: the displacement on the elements, the pressure linear "
            "between the vertices, and the faceted mesh of the round faces (the paired mesh area is 0.125 % under "
            "pi a L / 2 at h 2.5 mm). Measured beforehand with the independent code (the gap weighted by the "
            "vertices' hat functions, the pressure at the vertices, the true radial normal) on the worker's own "
            "meshes of this fixture: force over paired area -1.08 % (order 1) and -0.24 % (order 2) at h 2.5 mm, "
            "-0.29 % and -0.06 % at h 1.25 mm; u_r(b) -0.22 % and -0.14 %, then -0.06 % and -0.04 %; every vertex "
            "presses at both orders; the vertex pressures from -15.6 % to +7.0 % of q at order 1 and from -3.8 % "
            "to +1.2 % at order 2 at h 2.5 mm (-5.0 % to +4.2 % and -1.2 % to +0.9 % at h 1.25 mm). Gates, about "
            "three times what that code misses: the contact pressure (normal_force_n over paired_area_mm2) within "
            "3 % at order 1 and 1 % at order 2, u_r(b) within 1 % and 0.5 %, every vertex pressing, "
            "paired_area_mm2 at most pi a L / 2 = 157.08 mm2 and within 1 % of it; at order 2 the pressure at "
            "every slave vertex within 12 % of q. At order 1 the vertex pressures are reported, not gated, and the "
            "record carries W-CONTACT-P1-CURVED (section 11.9); at order 2 it does not. The turning: the same "
            "parts with the core's cut planes left free (its ends still held by symmetry, the tube held as "
            "before). Nothing then stops the core turning about its axis, which the true normal sees on the "
            "worker's uneven mesh (section 11.5): refused before the solve with CAD_STRUCTURE_ANCHOR, reason "
            "contact_free, bodies [body3], free one entry, the core's rotation about y with its axis at x = z = 0 "
            "within 1e-6 mm (rounding; the core's centroid is 4.24 mm off the axis); where along the axis the "
            "point lies (its y) is not gated."),
    },
}
# CT12's memory (section 11.10): the budgets set on the server's own counts (claude/cad17-contact-server 77eb876a0f,
# its count functions read during runs of this model): at h 0.6 mm the order 2 factor counts 2,716 MB (a measured
# peak of 3,405 MB when factored), the iteration 1,078 MB (peak 1,038 MB) and the mesh's estimate before meshing
# 1,407 MB; at order 1 the factor counts 257 MB (peak 309 MB) and the mesh's estimate is 442 MB
MEMORY12 = {
    "h_mm": 0.6, "direct_mb": 4500, "iterative_mb": 2000, "fits_o1_mb": 443,
    "text": (
        "The memory (section 11.10), on CT1's blocks at h 0.6 mm (about 27,000 tetrahedra), the budgets set on the "
        "server's own counts of this model: at order 2 the factor counts 2,716 MB (a measured peak of 3,405 MB), the "
        "iteration 1,078 MB (peak 1,038 MB), the mesh's own estimate before meshing 1,407 MB. At 4,500 MB the run "
        "factors: solver {preconditioner null, iterations 0, factorized true} and CT1's uniform state at 1e-9. At "
        "2,000 MB the factor does not fit and the iteration does: solver {preconditioner amg, iterations > 0, "
        "factorized false}, the normal force 1000 N within 1e-8 and the displacement within 1e-8 of the largest of the "
        "factored run's. At 2,000 MB on a machine without PyAMG (the runner hides it from the solve) the run is refused "
        "with contact_memory, unknowns, contact_vertices, need_mb and direct_mb above limit_mb, limit_mb as set, "
        "element_order 2 and iterative unavailable. A refusal with PyAMG present is not reachable through the memory "
        "setting: the iteration's count (about 40 kB per tetrahedron and what the run holds) stays below the mesh's "
        "own estimate (57 kB per tetrahedron), so a budget that lets the mesh through lets the iteration through. At "
        "order 1 the factor counts 257 MB, below the mesh's estimate of 442 MB, so no budget reaches contact_memory on "
        "a model of minutes; instead, at 443 MB, a run that fits (measured peak 309 MB) must solve, as section 11.10 "
        "says no run that fits is refused: CT1's uniform state at 1e-9."),
}
OVERLAP_TEXT = (
    "The sides' passing between the vertices, max_overlap_mm, is compared with the independent code's on the same mesh "
    "(as section 11.8 defines max_overlap_mm, the overlaps of version 11: the largest max(0, -(u_master - u_slave) . n) at "
    "the pair's coincident nodes, its vertices and at order 2 its edge nodes, n the area-weighted mean normal of the "
    "slave's facets of the pair that meet at the node, u the code's own displacement), within twice that code's own change from h to h/2 and at least 5 %, as the "
    "coordinator asked (2027-01-01): a wrong normal can leave the weighted gaps at zero while the sides pass, 0.204 mm "
    "in CT19 on f3822c5da2.")
# CT19 to CT21: the tolerances against the independent code (cad_contact_reference.solve, the normal of each slave
# triangle), measured with it on the worker's meshes of the fixtures before the fix (2027-01-01): twice that code's own
# relative change from the run's mesh to the same model meshed at half the size, and at least 5 % (CT6's rule)
MEASURED22 = {
    "CT19": {
        "normal_force_tol": 0.05, "force_tol": 0.05, "share_tol": None, "overlap_tol": {1: 1.058, 2: 0.658},
        "text": (
            "A steel cup (body3: the profile (0, 0), (15, 0), (15, 15), (10, 15), (10, 5), (0, 5) mm in (r, y)) with a "
            "blind hole of radius 10 mm and 10 mm deep, and a steel pin (body6: radius 10 mm, 10 mm long) seated in "
            "it, both revolved by 90 degrees about y: the pin touches the hole's wall (a cylinder) and its bottom (a "
            "plane), and the two faces are one contact pair (the pin the slave). Each body's two cut planes are held "
            "by symmetry (a condition per body), the cup's bottom held, 10 MPa on the pin's top (783 N on the mesh's "
            "faceted quarter disk at h 2.5 mm); order 1 and 2 at h 2.5 mm. Statics: the symmetry planes (z = 0 and "
            "x = 0) take no force along y, so the contact's force on the pin along y equals the load on it, and the "
            "cup's bottom reaction along y equals the total load, each within 1e-9. The record's mesh solved again by "
            "the independent code: normal_force_n within 5 %, force_n within 5 % of the code's -sum p n dA, the area "
            "within one ring and the pressing vertices differing only next to the code's boundary. Measured with that "
            "code beforehand: normal force 1037.05 N at h 2.5 mm and 1017.92 N at h 1.25 mm at order 1 (1.8 % apart), "
            "1014.97 and 1006.99 N at order 2 (0.8 %); force (-161.4, 783.0, 162.7) and (-149.6, 784.1, 149.2) N at "
            "order 1 (2.2 %), (-147.2, 783.0, 148.4) and (-142.4, 784.1, 142.2) N at order 2 (1.0 %): twice each is "
            "below 5 %, so 5 %. At order 1 the record carries W-CONTACT-P1-CURVED, at order 2 not. Every contact run's "
            "checks (every_contact_run) apply. " + OVERLAP_TEXT + " Measured: 2.666e-5 mm at h 2.5 mm and 1.256e-5 mm "
            "at h 1.25 mm at order 1 (52.9 % apart, so 105.8 %), 6.266e-5 and 4.203e-5 mm at order 2 (32.9 %, so "
            "65.8 %).")},
    "CT20": {
        "normal_force_tol": 0.112, "force_tol": 0.05, "share_tol": 0.05, "overlap_tol": {1: 0.991, 2: 0.991},
        "text": (
            "A steel block 40 x 12 x 12 mm (body3) with two blind holes of radius 4 mm, 8 mm deep, at x = 10 and "
            "30 mm, and a steel bar 40 x 12 x 6 mm (body10) 1 mm above the block with two pins of radius 4 mm down into "
            "the holes to their bottoms: one pair touching in two places, on two cylinders and two discs (the bar the "
            "slave). The block's bottom held, 1 MPa on the bar's top (480 N); the bar is held only through the "
            "contact; order 1 and 2 at h 2 mm. Statics: the contact's force on the bar along z equals its load and the "
            "block's bottom reaction the total load, within 1e-9; the moment about the load's centre (20, 6, 19) mm of "
            "the pressure's force on the bar balances that of its load within the bend bound of every_contact_run. "
            "By the mirror x -> 40 - x the pins share the load equally, 240 N each; on the mesh, which is not mirrored, "
            "each pin's share is compared with the independent code's on the same mesh. Against that code: "
            "normal_force_n within 11.2 %, force_n within 5 %, each pin's vertical share (the pressure's force over "
            "the slave triangles on each side of x = 20 mm) within 5 %, the area within one ring and the pressing "
            "vertices differing only next to its boundary. Measured with that code beforehand on the worker's meshes "
            "of this fixture (the mesh of a separated run with the bar held, the contact solved by the code alone): "
            "normal force 836.82 N at h 2 mm and 790.01 N at h 1 mm at order 1 (5.6 % apart, so 11.2 %), 813.62 N at "
            "order 2 at h 2 mm; force (0, 0, 480.0) N at both; shares 239.88 and 240.12 N at h 2 mm, 240.05 and 239.95 "
            "N at h 1 mm (0.07 %), 240.00 and 240.00 N at order 2: twice the change is below 5 %, so 5 %. Order 2 "
            "takes order 1's change (its mesh at h 1 mm has about 300,000 unknowns at order 2). " + OVERLAP_TEXT +
            " Measured: 9.424e-6 mm at h 2 mm and 4.755e-6 mm at h 1 mm at order 1 (49.5 % apart, so 99.1 %, order 2 "
            "the same), 1.938e-5 mm at order 2 at h 2 mm.")},
    "CT21": {
        "normal_force_tol": 0.05, "force_tol": 0.05, "share_tol": None, "overlap_tol": {1: 0.695, 2: 0.531},
        "text": (
            "A steel cup (body3: (0, 0), (15, 0), (15, 20), (10, 20), (10, 12), (5, 12), (5, 5), (0, 5) mm in (r, y)) "
            "with a stepped hole, radius 5 mm from y 5 to 12 mm and radius 10 mm from 12 to 20 mm, and a steel stepped "
            "pin (body6) filling it, both revolved by 90 degrees about y: one pair over two cylinders, the shoulder "
            "(an annulus) and the bottom (a disc), the pin the slave. Supports and load as CT19 (10 MPa on the pin's "
            "top, 783 N); order 1 and 2 at h 2.5 mm. Statics as CT19, within 1e-9. Against the independent code on the "
            "record's mesh: normal_force_n and force_n within 5 %, the area within one ring, the pressing vertices as "
            "CT19. Measured with that code beforehand: normal force 1053.16 N at h 2.5 mm and 1040.45 N at h 1.25 mm "
            "at order 1 (1.2 %), 1051.85 and 1038.80 N at order 2 (1.2 %); force (-174.0, 783.0, 171.4) and "
            "(-163.9, 784.1, 163.6) N at order 1 (1.6 %), (-172.7, 783.0, 170.9) and (-162.7, 784.1, 162.5) N at "
            "order 2 (1.6 %): 5 %. " + OVERLAP_TEXT + " Measured: 2.200e-5 mm at h 2.5 mm and 1.436e-5 mm at "
            "h 1.25 mm at order 1 (34.7 %, so 69.5 %), 6.350e-5 and 4.665e-5 mm at order 2 (26.5 %, so 53.1 %).")},
}
# CT25 and CT26: the tolerances against the independent code (cad_contact_reference.solve), measured with it before
# the fix (2027-01-01) on the worker's meshes of the fixtures: twice that code's own relative change from the run's
# mesh to the same model meshed at half the size, and at least 5 % (CT6's rule), each run's order taking the change
# measured at its coarser mesh (the finer run changes less); the overlap as section 11.8 defines it
#: CT34: the gate on the side force against the independent code on the record's own curved mesh with the true torus
#: (filled from a measurement on runs where both solve the same problem; see its text)
#: CT38, cad_tube_ring_reference.py (python tests/simcase/cad_tube_ring_reference.py 1 2 4 8 16): the axisymmetric
#: tube in a ring at order 2, k = 16 (h 0.0625 mm): the total radial contact force (N) and the mean contact pressure
#: over y 6 to 9 mm (Pa). The force converges slowly, the held corner where the contact meets y = 0 being singular
#: (order 2: 83.375, 82.475, 81.907, 81.545, 81.317 N at k = 1 to 16, about 0.5 % still to go); the band's pressure
#: is converged (251.8780 kPa, the last two meshes within 1.4e-5). Lame's compound cylinder gives 255.2727 kPa at
#: the contact far from both ends, 1.3 % above the band's: the tube is 10 mm long, the ends are near.
M38 = {"force_n": 81.31672926658644, "band_pressure_pa": 251877.99530208952, "text": (
    "A steel tube (body6: r 3 to 5 mm) in a steel ring (body3: r 5 to 8 mm), both 10 mm long (y 0 to 10 mm), revolved "
    "through 360 degrees, touching on the cylinder r = 5 mm (frictionless contact, the tube the slave); both held at "
    "y = 0 (their bottom faces fixed), 1 MPa in the tube's bore. Order 1 at h 2, 1.5, 1.25 and 1 mm and order 2 at h 2 "
    "mm. On claude/cad21-contact-cases-6 bcbb05844c order 1 at h 1.25 and 1 mm ends with CAD_STRUCTURE reason "
    "contact_settle; it must solve at every size. Each run is compared with the axisymmetric solution of the "
    "independent cad_tube_ring_reference.py (four- and nine-node quadrilaterals in (r, y), node-to-node frictionless "
    "contact with an active set; the contact stays closed from y = 0 to 10 mm): the total radial contact force "
    "81.3167 N (normal_force_n) and the mean contact pressure over y 6 to 9 mm, away from the held end, 251.878 kPa "
    "(the pressure linear on each slave triangle, the triangles whose centroid lies in the band). Each gate is twice "
    "the independent 3D code's own difference from the axisymmetric value on the run's own mesh "
    "(cad_contact_reference.solve on the record's mesh with the cylinder's true normal), at least 1 %: what the mesh "
    "allows, taken from a code that is not the server's; where that code's active set cycles near the held end (order "
    "1 at h 1.5 mm), it solves the same complementarity as a convex problem by NNLS (nnls_fallback). Far from both "
    "ends Lame's compound cylinder gives 255.273 kPa, "
    "which the band's 251.878 kPa is within 1.3 % of.")}


M34 = {"lateral_tol": 1e-4, "text": (
    "A pin of radius 10 mm seated in a blind hole 10 mm deep, the hole's bottom corner and the pin's rounded alike so "
    "that the two coincide on a torus strip (CT31's filleted pin with a larger fillet), a quarter (both cut planes of "
    "each body held by symmetry), the hole's block held at its bottom, 10 MPa on the pin's top, the pin the slave; "
    "order 2 with element_shape curved at h 8 mm, the fillet 3 mm with curve_tolerance_mm 3, and then 1 mm with 2 mm. "
    "Statics, within 1e-9: the contact's force on the pin along y equals its load and the held bottom's reaction the "
    "total load. Against the independent code solving the record's own mesh, curved (the record's edge_nodes_m as "
    "scikit-fem's isoparametric MeshTet2), with the contact conditions on the true normals of the closed-form "
    "cylinder and torus (contact_normal surfaces, a 36-point rule on each curved facet): the contact's force across "
    "the axis within 1e-4 of the code's. Where the two solve the same problem, CT26's curved pin and sphere on the "
    "fixed server cd0046dc9a, that force agreed within 1.3e-6 and 1.4e-7 (measured 2027-01-02): the gate is about 80 "
    "times that. On cd0046dc9a itself, before the fix: 406.35 N against the code's 305.83 N with the 3 mm fillet "
    "(32.9 %), 250.45 against 222.52 N with the 1 mm fillet (12.6 %).")}

MEASURED25 = {
    "arc_r50": {"normal_force_tol": {1: 0.05}, "force_tol": {1: 0.05}, "overlap_tol": {1: 1.619}},
    "arc_r200": {"normal_force_tol": {2: 0.05}, "force_tol": {2: 0.05}, "overlap_tol": {2: 1.598}},
    "sphere_seat": {"normal_force_tol": {1: 0.05, 2: 0.05}, "force_tol": {1: 0.05, 2: 0.05},
                    "overlap_tol": {1: 0.314, 2: 0.283}},
    "text": (
        "Shallow curved contacts where the pressure varies along the curve (the second review, 2027-01-01). Arcs: a thin "
        "steel seat (body3, r 47 to 50 mm, y 0 to 10 mm) and a steel arc piece on it (body6, r 50 to 53 mm, stepped so "
        "that its outer face spans only y 0 to 3 mm), both revolved about y by the angle whose arc at r 50 mm is 10 mm "
        "(11.46 degrees); the seat's inner face held, the piece held by dy = dz = 0 on its z = 0 plane, 1000 N toward "
        "the axis at the middle angle spread over the piece's outer face, so the pressure varies across the contact "
        "(the load is low on the piece) and along it; the piece the slave; order 1 at h 2 and 1 mm. The same with r 200 "
        "mm and an arc of 20 mm (5.73 degrees, r 197 to 203 mm), order 2 at h 2 and 1 mm. A spherical cap (body6: the "
        "sphere of radius 10 mm about (0, 10) mm in (r, y) below y = 3.572 mm, its rim at 50 degrees from the pole) in a "
        "block with its cavity (body3, r 0 to 12 mm, y -3 to 3.572 mm), a quarter revolved by 90 degrees, both cut "
        "planes of each body held by symmetry, the block's bottom held, 10 MPa on the cap's top; orders 1 and 2 at h 3 "
        "mm. Statics, within 1e-9: on the arcs the dy = dz support takes no force along x, so the contact's force on the "
        "piece along x equals its load and the seat's reaction the total load; on the cap the symmetry planes take no "
        "force along y. Against the independent code on the record's mesh: normal_force_n and force_n within 5 %, the "
        "area within one ring, the pressing vertices differing only next to its boundary, and max_overlap_mm as section "
        "11.8 defines it. Measured with that code beforehand (the fixed server's meshes; for r 200 mm, which that "
        "server refuses with reason contact, the mesh of a separated run with the piece held): r 50 order 1, normal "
        "force 1001.754 N at h 2 mm and 1001.773 N at h 1 mm, overlap 3.359e-5 and 6.403e-6 mm (80.9 %, so 161.9 %); "
        "r 200 order 2, 1000.423 and 1000.425 N, overlap 3.444e-5 and 6.929e-6 mm (79.9 %, so 159.8 %); "
        "the cap solved with its sphere's true normal (contact_normal surfaces, as section 11.5 and the server), order 1 "
        "553.503 and 555.440 N at h 3 and 1.5 mm, overlap 2.379e-5 and 2.006e-5 mm (15.7 %, so 31.4 %), order 2 "
        "554.122 and 555.768 N, overlap 3.159e-5 and 2.713e-5 mm (14.1 %, so 28.3 %); every force within 1.0 % "
        "between the two meshes, so 5 %. (Registered first with the triangles' normals in the code, a different "
        "problem from the server's: 553.212 and 555.081 N, overlap 1.083e-5 and 1.137e-5 mm at order 1, so 10.0 %; "
        "554.282 and 555.579 N, 1.701e-5 and 1.761e-5 mm at order 2, so 7.1 %.) Each run lists its surface, so "
        "every_contact_run checks the force with the true normal."),
    "curved": {
        "pin_tol": 0.05, "sphere_tol": 0.05,
        "text": (
            "element_shape curved at order 2 (version 16 section 17; straight leaves the key out): CT19's pin in its blind hole at h 2.5 mm, and "
            "CT25's spherical cap in its seat at h 3 mm with the cap the slave and then the seat the slave, each run "
            "with straight and with curved elements. Each curved run must solve, meet the statics of its straight twin "
            "(within 1e-9), pass every_contact_run (the curved elements' area added to the force check's bound) and "
            "give a normal force within 5 % of its straight twin's: twice the independent code's own change of the "
            "order 2 normal force from h to h/2, and at least 5 % (the pin 0.79 %, CT19; the cap 0.23 %, CT25).")},
}

def cylinder(point_mm, axis, radius_mm):
    return {"kind": "cylinder", "point_mm": point_mm, "axis": axis, "radius_mm": radius_mm}


def cone(apex_mm, axis, half_angle_deg):
    return {"kind": "cone", "apex_mm": apex_mm, "axis": axis, "half_angle_deg": half_angle_deg}


def sphere(centre_mm, radius_mm):
    return {"kind": "sphere", "centre_mm": centre_mm, "radius_mm": radius_mm}


def torus(centre_mm, axis, major_mm, minor_mm):
    return {"kind": "torus", "centre_mm": centre_mm, "axis": axis, "major_mm": major_mm, "minor_mm": minor_mm}


PATCH = 1e-9          # a state the elements represent exactly: rounding only (CT1, CT2, CT3, CT11, CT14a)


def face(name, body="body3", feature="extrude2", sketch="sketch1"):
    return f"{body}/{feature}/{sketch}/{name}"


def upper(name):
    return face(name, "body7", "extrude6", "sketch5")


LOW_SIDES = [face(f"side/{s}") for s in ("left", "right", "bottom", "top")]
UP_SIDES = [upper(f"side/r-{s}") for s in ("left", "right", "bottom", "top")]


def material(body, name):
    return {"op": "set_material", "body": body, **MATERIALS[name]}


def cond(kind, faces, **values):
    return {"op": "set_condition", "kind": kind, "faces": faces, **values}


def contact(slave, master):
    return {"op": "set_interface", "bodies": [slave, master], "state": "contact"}


def study(order, **extra):
    return {"kind": "structural", "element_order": order, **extra}


def state(slave, master, name):
    return {"op": "set_interface", "bodies": [slave, master], "state": name}


def moves(*groups):
    """One entry of a refusal's free (section 11.6): the groups that move in it, each (bodies, motion)."""
    return {"moves": [{"bodies": list(b), "motion": m} for b, m in groups]}


def shift(axis):
    return {"kind": "translation", "axis": axis}


def turn(axis, point_mm):
    return {"kind": "rotation", "axis": axis, "point_mm": point_mm}


# contact_lifts: the balance's certificate need not be unique (section 11.6), so its motion is checked by what makes it
# a certificate, not by its axis or point (the coordinator's decision, 2027-01-01)
CERTIFICATE = {
    "motion": "rebuilt from the entry's kind and fields (version 11 section 9), one rigid motion r(x) per group listed",
    "moves_only": "the groups listed in the entry; no other group moves",
    "load_work": "the load's work along the motion is positive: sum over the loads of F . r(x) > 1e-9 of the sum of "
                 "|F| times the largest |r| over the model",
    "closes_no_vertex": "at every slave vertex of every registered contact area, (r_master(x) - r_slave(x)) . n_s >= "
                        "-1e-9 of the largest |r| over those vertices (n_s the slave face's true normal)",
    "moves_no_support": "every supported component (fixed, displacement and symmetry faces) moves by at most 1e-9 of the "
                        "largest |r| over the model",
}


def lifts(bodies):
    """A contact_lifts refusal's params: one entry naming the group, its motion checked as a certificate."""
    return {"reason": "contact_lifts", "bodies": bodies, "free": [{"moves": [{"bodies": bodies,
                                                                               "motion": "certificate"}]}],
            "one_way": True}


def uniform_expect(layers, pressure_pa, area_mm2, slave, tag):
    """The checks of a uniform stack (CT1, CT3, CT11, CT14a): every node's displacement is the closed form's, the
    pressure is the same at every slave vertex, every vertex presses, the force is pressure x area."""
    tops = O.stack_under_pressure(layers, pressure_pa)
    sign = -1.0 if slave == "lower" else 1.0           # the slave's outward normal is +z below, -z above
    return {
        "displacement_z_m": {"piecewise_linear_in_z": {"z_mm": [0.0] + [1e3 * sum(t for t, _, _ in layers[:i + 1])
                                                                   for i in range(len(layers))],
                                                       "value_m": [0.0] + tops},
                             "tol": {"abs_of_max": PATCH}},
        "displacement_xy_m": {"value": 0.0, "tol": {"abs_of_max": PATCH}},
        "contacts": {tag: {
            "normal_force_n": {"value": pressure_pa * area_mm2 * 1e-6, "tol": {"rel": PATCH}},
            "force_n": {"value": [0.0, 0.0, sign * pressure_pa * area_mm2 * 1e-6], "tol": {"abs_of_norm": PATCH}},
            "area_mm2": {"value": area_mm2, "tol": {"rel": PATCH}},
            "paired_area_mm2": {"value": area_mm2, "tol": {"rel": PATCH}},
            "pressing_vertices": "vertices",
            "pressure_pa_every_vertex": {"value": pressure_pa, "tol": {"rel": PATCH}},
            "max_gap_mm": {"max_of_max_displacement": PATCH},
            "max_overlap_mm": {"max_of_max_displacement": PATCH}}},
        "contact_work_j": {"max_of_load_work": PATCH},
        "warnings": "none"}


def faces_expect(tag):
    """surface.contact_faces of a pair (section 11.8), against the record's own values: the pressure integrated over
    the triangles (linear between the vertices) is normal_force_n, the triangles' area is paired_area_mm2 and the largest
    vertex pressure is the value of surface.contact_pressure_max, each within 1e-5 (the map's 32-bit floats)."""
    return {"contact_faces": {tag: {"pressure_integral_n": {"equals": "normal_force_n", "tol": {"rel": 1e-5}},
                                    "area_mm2": {"equals": "paired_area_mm2", "tol": {"rel": 1e-5}},
                                    "max_pressure_pa": {"equals": "contact_pressure_max", "tol": {"rel": 1e-5}}}}}


FACES_TEXT = (" The map of the contact (surface.contact_faces) agrees with the record within 1e-5, the precision of its "
              "32-bit floats: the pressure integrated over its triangles is normal_force_n, their area paired_area_mm2 and "
              "the largest vertex pressure contact_pressure_max.")


def build():
    m = MATERIALS
    cases = []
    stack = [(0.005, m["steel"]["young_modulus"], m["steel"]["poisson_ratio"])] * 2
    holding = [cond("symmetry", LOW_SIDES + UP_SIDES), cond("fixed", [face("start")])]

    # CT1: the uniform stack at both orders, the slave either way
    runs = []
    for order in (1, 2):
        for slave, first in (("lower", ("body3", "body7")), ("upper", ("body7", "body3"))):
            runs.append({"op": "run", "label": f"o{order}-{slave}", "interface": contact(*first), "study": study(order),
                         "h_mm": 2.5, "expect": {**uniform_expect(stack, 1e7, 100.0, slave, "~body3|body7"),
                                                 **faces_expect("~body3|body7")}})
    cases.append({
        "id": "CT1", "criteria": [1, 2], "status": "wired",
        "title": "Two blocks pressed through a contact: a uniform sigma_zz = -p, p at every vertex, either slave",
        "start": "stack",
        "steps": [material("body3", "steel"), material("body7", "steel"), *holding,
                  cond("pressure", [upper("end")], pa=1e7), *runs,
                  {"op": "compare_runs", "labels": ["o1-lower", "o1-upper"], "field": "displacement",
                   "tol": {"abs_of_max": PATCH}},
                  {"op": "compare_runs", "labels": ["o2-lower", "o2-upper"], "field": "displacement",
                   "tol": {"abs_of_max": PATCH}}],
        "expect_text": (
            "Two 10 x 10 x 5 mm steel blocks (E 200 GPa, nu 0.3), body7 on body3, in contact over 100 mm2; the eight "
            "side faces held by symmetry, body3's bottom held, 10 MPa on body7's top; order 1 and order 2 at h 2.5 mm, "
            "with body3 and then body7 as the slave (the first body of the entry). Every layer is in uniaxial strain, "
            "sigma_zz = -p: u_z = -p z / E_oed, E_oed = E (1 - nu) / ((1 + nu)(1 - 2 nu)) = 269.2 GPa, -0.18571 um at "
            "the contact and -0.37143 um at the top; u_x = u_y = 0. The pressure is 10 MPa at every slave vertex, "
            "every vertex presses, normal_force_n is 1000 N and force_n is (0, 0, -1000) N on body3 as slave and "
            "(0, 0, +1000) N on body7; area_mm2 = paired_area_mm2 = 100. Each is exact in both element orders, so "
            "each is gated at 1e-9 (of the largest displacement for displacements, gaps and overlaps, of the load's "
            "work for contact_work_j, relative otherwise), and the two slaves give the same displacement within 1e-9 "
            "of the largest. No warning." + FACES_TEXT),
    })

    # CT2: pulled apart
    d = 0.01
    runs = [{"op": "run", "label": f"o{order}", "interface": contact("body3", "body7"), "study": study(order),
             "h_mm": 2.5, "expect": {"contacts": {"~body3|body7": {
                 "normal_force_n": {"value": 0.0, "exact": True}, "force_n": {"value": [0.0, 0.0, 0.0], "exact": True},
                 "pressing_vertices": 0, "area_mm2": {"value": 0.0, "exact": True},
                 "max_gap_mm": {"value": d, "tol": {"rel": PATCH}}}},
                 "max_von_mises_pa": {"value": 0.0, "tol": {"abs": PATCH * 200e9 * d / 5}},
                 "body_max_displacement_mm": {"body3": {"value": 0.0, "tol": {"abs": PATCH * d}}},
                 "warnings": "none"}} for order in (1, 2)]
    cases.append({
        "id": "CT2", "criteria": [1], "status": "wired",
        "title": "CT1 pulled apart by a displacement of the top block: no force, no vertex pressing, the gap imposed",
        "start": "stack",
        "steps": [material("body3", "steel"), material("body7", "steel"), *holding,
                  cond("displacement", [upper("end")], dz=d), *runs],
        "expect_text": (
            "CT1's blocks and supports with body7's top moved up by dz = 0.01 mm instead of the pressure (held by "
            "its own supports: the side symmetry and the displacement), order 1 and 2 at h 2.5 mm. body7 translates "
            "rigidly: normal_force_n, force_n and area_mm2 are exactly 0 and no vertex presses (an open contact "
            "carries nothing, not a small force); max_gap_mm is 0.01 within 1e-9; no stress anywhere (von Mises at "
            "most 1e-9 of E d / H = 0.4 Pa) and body3 does not move (1e-9 of d)."),
    })

    # CT3: two materials in series
    series = [(0.005, m["steel_nu0"]["young_modulus"], 0.0), (0.005, m["aluminium_nu0"]["young_modulus"], 0.0)]
    tops = O.stack_under_pressure(series, 1e7)
    cases.append({
        "id": "CT3", "criteria": [1], "status": "wired",
        "title": "Steel and aluminium blocks in series, nu 0: the approach p (H1 / E1 + H2 / E2)",
        "start": "stack",
        "steps": [material("body3", "steel_nu0"), material("body7", "aluminium_nu0"), *holding,
                  cond("pressure", [upper("end")], pa=1e7)]
        + [{"op": "run", "label": f"o{order}", "interface": contact("body3", "body7"), "study": study(order),
            "h_mm": 2.5, "expect": uniform_expect(series, 1e7, 100.0, "lower", "~body3|body7")} for order in (1, 2)],
        "expect_text": (
            f"CT1's blocks with body3 steel (E 200 GPa) and body7 aluminium (E 70 GPa), both nu 0, 10 MPa on the top, "
            f"order 1 and 2 at h 2.5 mm. u_z = {tops[0] * 1e6:.5f} um at the contact (p H1 / E1) and "
            f"{tops[1] * 1e6:.5f} um at the top (p (H1 / E1 + H2 / E2)), linear in each block; 10 MPa at every "
            "vertex; 1000 N. Exact at both orders: gated at 1e-9 as CT1."),
    })

    # CT4: two cantilevers that slide
    beams = O.sliding_cantilevers(0.1, 0.01, 0.005, m["steel"]["young_modulus"], 10.0)
    g4 = MEASURED.get("CT4", {})
    cases.append({
        "id": "CT4", "criteria": [3], "status": "wired",
        "title": "Two stacked cantilevers that slide: the tip deflection F L^3 / (6 E I), four times the bonded one",
        "start": "beams",
        "steps": [material("body3", "steel"), material("body7", "steel"),
                  cond("fixed", [face("side/left"), upper("side/r-left")]),
                  cond("force", [upper("side/r-right")], fx=0, fy=0, fz=-10.0),
                  {"op": "run", "label": "contact", "interface": contact("body3", "body7"), "study": study(2),
                   "h_mm": 2.5, "expect": {
                       "tip_deflection_m": {"measure": "minus the mean u_z over body7's side/r-right face",
                                            "value": beams["tip_m"], "tol": {"rel": g4.get("tip_tol")}},
                       "slip_m": {"measure": "the mean, over the contact's slave vertices at x = 100 mm, of u_x of "
                                             "the master's coincident vertex minus the slave's",
                                  "value": -beams["slip_m"], "tol": {"rel": g4.get("slip_tol")}}}},
                  {"op": "run", "label": "bonded", "interface": None, "study": study(2), "h_mm": 2.5,
                   "expect": {"tip_deflection_m": {"measure": "as in the contact run",
                                                   "value": beams["bonded_tip_m"],
                                                   "tol": {"rel": g4.get("bonded_tol")}}}},
                  {"op": "ratio", "of": ["contact", "bonded"], "quantity": "tip_deflection_m",
                   "value": 4.0, "tol": {"rel": g4.get("ratio_tol")}}],
        "expect_text": g4.get("text", "(filled from the measurement)"),
    })

    # CT5: a core in a tube
    core = (m["aluminium"]["young_modulus"], m["aluminium"]["poisson_ratio"])
    tube = (m["steel"]["young_modulus"], m["steel"]["poisson_ratio"])
    lame = O.compound_cylinder(0.01, 0.02, core, tube, 1e7)
    g5 = MEASURED.get("CT5", {})
    core_face = lambda s: f"body3/revolve2/sketch1/{s}"
    tube_face = lambda s: f"body6/revolve5/sketch4/{s}"
    core_ends = [core_face(s) for s in ("side/top", "side/bottom")]
    tube_sym = [tube_face(s) for s in ("start", "end", "side/e-top", "side/e-bottom")]
    sym5 = [core_face(s) for s in ("start", "end")] + core_ends + tube_sym

    def ct5_expect(order):
        vertex = ({"pressure_pa_every_vertex": {"value": lame["contact_pa"], "tol": {"rel": g5.get("vertex_tol_o2")}}}
                  if order == 2 else {})
        return {
            "contact_pressure_pa": {"measure": "normal_force_n / paired_area_mm2 of ~body3|body6",
                                    "value": lame["contact_pa"], "tol": {"rel": g5.get(f"q_tol_o{order}")}},
            "outer_radial_displacement_m": {"measure": "the mean radial displacement of the nodes of body6's "
                                                       "side/e-right face",
                                            "value": lame["u_outer_m"], "tol": {"rel": g5.get(f"u_tol_o{order}")}},
            "contacts": {"~body3|body6": {"pressing_vertices": "vertices",
                                          "paired_area_mm2": {"value": 157.07963267948966,
                                                              "at_most": True, "tol": {"rel": 0.01}},
                                          **vertex}},
            "warnings": {"includes": ["W-CONTACT-P1-CURVED"]} if order == 1 else
            {"excludes": ["W-CONTACT-P1-CURVED"]},
            **({"reported": ["the pressure at each slave vertex"]} if order == 1 else {})}
    cases.append({
        "id": "CT5", "criteria": [3], "status": "wired",
        "title": "A solid aluminium cylinder in a steel tube under outer pressure: Lame's compound cylinder",
        "start": "core_in_tube",
        "steps": [material("body3", "aluminium"), material("body6", "steel"), cond("symmetry", sym5),
                  cond("pressure", [tube_face("side/e-right")], pa=1e7)]
        + [{"op": "run", "label": f"o{order}", "interface": contact("body3", "body6"), "study": study(order),
            "h_mm": 2.5, "surfaces": [cylinder([0, 0, 0], [0, 1, 0], 10)], "expect": ct5_expect(order)}
           for order in (1, 2)]
        + [{"op": "start", "fixture": "core_in_tube"}, material("body3", "aluminium"), material("body6", "steel"),
           cond("symmetry", core_ends + tube_sym), cond("pressure", [tube_face("side/e-right")], pa=1e7),
           {"op": "refused", "label": "turns", "interface": contact("body3", "body6"), "study": study(2),
            "h_mm": 2.5, "code": "CAD_STRUCTURE_ANCHOR", "when": "before_solve",
            "params": {"reason": "contact_free", "bodies": ["body3"],
                       "free": [moves((["body3"], turn("y", [0.0, "not gated", 0.0])))]},
            "params_tol": {"free/0/moves/0/motion/point_mm/0": {"abs": 1e-6},
                           "free/0/moves/0/motion/point_mm/2": {"abs": 1e-6}}}],
        "expect_text": g5.get("text", "(filled from the measurement)"),
    })

    # the T on a plate: CT6, CT14b and CT15 (a full model; held by dx = dy = 0 on the cap's top, free to tip)
    def tee_steps(load):
        return [material("body3", "steel"), material("body7", "steel"), cond("fixed", [face("start")]),
                cond("displacement", ["body7/extrude10/sketch9/end"], dx=0, dy=0), load]
    boss_top = "body7/extrude13/sketch12/end"
    tee_text = ("A steel plate 40 x 20 x 5 mm (body3, bottom held) with a steel T standing on it (body7): a stem "
                "20 x 10 x 10 mm centred on the plate (its base, 200 mm2, the contact), a cap 40 x 10 x 5 mm on the "
                "stem and a boss 4 x 4 x 2 mm on the cap. The cap's top is held by dx = dy = 0, which holds the T "
                "against sliding and turning about z but leaves it free to tip about an axis in that face: only "
                "the contact holds it down and against tipping (section 11.6). ")
    # CT6: eccentric, part of the contact lifts; against the independent code on the same mesh
    cases.append({
        "id": "CT6", "criteria": [4], "status": "wired",
        "title": "An eccentric load on a T standing on a plate, part of the contact lifting: against an independent "
                 "code on the same mesh",
        "start": "tee_e6",
        "steps": tee_steps(cond("force", [boss_top], fx=0, fy=0, fz=-1000.0))
        + [{"op": "run", "label": f"o{order}", "interface": contact("body3", "body7"), "study": study(order),
            "h_mm": 2.0, "expect": {"contacts": {"~body3|body7": {
                "normal_force_n": {"value": 1000.0, "tol": {"rel": PATCH}},
                "force_n": {"value": [0.0, 0.0, -1000.0], "tol": {"abs_of_norm": PATCH}}}},
                **(faces_expect("~body3|body7") if order == 1 else {})}} for order in (1, 2)]
        + [{"op": "same_mesh_contact_reference", "label": f"o{order}", "reference": "cad_contact_reference.solve",
            "expect": {
                "area_mm2": {"tol": {"abs": "the width of the lift line, 10 mm, times the largest edge of the "
                                            "contact's slave triangles (one ring, section 11.8)"}},
                "pressing_vertices": {"differ_only_within": "one slave triangle of the boundary between the "
                                                           "reference's pressing and open vertices"},
                "max_gap_mm": {"tol": {"rel": "twice the reference's own change from this mesh to the run's mesh at "
                                              "half the size, and at least 0.05"},
                               **({"at_half_stored": CT6_HALF_O2} if order == 2 else {})},
                "centre_of_pressure_x_mm": {"measure": "sum of p w x over sum of p w on the slave vertices of "
                                                       "field.contacts, w the vertex's third of its slave triangles",
                                            "value": 26.0, "tol": {"abs": "the largest edge of the contact's "
                                                                          "slave triangles"}},
                "if_mesh_not_whole": "not_compared"}} for order in (1, 2)],
        "expect_text": tee_text + (
            "1000 N down on the boss's top, its centre at x = 26 mm, 6 mm from the middle of the 20 mm base (beyond "
            "a third of the half-width, where a rigid block would start to lift); order 1 and 2 at h 2 mm. Statics: "
            "the contact's total force is 1000 N (1e-9) centred at x = 26 mm, nothing horizontal acting on the T. "
            "The record's mesh is solved again by cad_contact_reference.py (scikit-fem at the same order, the gap "
            "weighted by the slave vertices' hat functions, the pressure at those vertices linear between them, the "
            "faces' normal, a primal-dual active set): section 11.5's discretization as written, by other code, whose "
            "details (how the weights are summed, where the active set stops) need not be the engine's; so the area, "
            "the pressing vertices and the gap are compared at tolerances of the discretization, set here. Measured "
            "with it at order 1 on the worker's meshes of this fixture: at h 2 mm 60 of 111 slave vertices press, "
            "over 106.34 of the 200 mm2, the centre of the vertex forces at x = 26.097 mm and the largest gap "
            "4.247e-4 mm; at h 1 mm 200 of 365, 110.74 mm2, 26.031 mm and 4.773e-4 mm (the gap 12.4 % apart). The "
            "tolerances: the area within one ring of slave triangles along the 10 mm lift line "
            "(the record's area can overestimate by about that, section 11.8), the pressing vertices differing only "
            "next to the boundary of the reference's pressing set, max_gap_mm within twice the reference's own change "
            "between the run's mesh and the same model meshed at half the size (and at least 5 %), the centre of the "
            "vertex pressures within one edge of 26 mm. A record whose mesh cannot be read whole is reported as not "
            "compared, never as passed." + FACES_TEXT.replace(" The map", " At order 1 the map")),
    })

    # CT7: held only through the contact, with and without symmetry planes
    corner = [face("side/left"), face("side/bottom"), upper("side/r-left"), upper("side/r-bottom")]
    cases.append({
        "id": "CT7", "criteria": [5], "status": "wired",
        "title": "A block on a plate held only through the contact: contact_free without planes, solved with two",
        "start": "block_on_plate",
        "steps": [material("body3", "steel"), material("body7", "steel"), cond("fixed", [face("start")]),
                  cond("force", [upper("end")], fx=0, fy=0, fz=-1000.0), contact("body3", "body7"),
                  {"op": "refused", "label": "free", "study": study(1), "h_mm": 2.5, "code": "CAD_STRUCTURE_ANCHOR",
                   "when": "before_solve",
                   "params": {"reason": "contact_free", "bodies": ["body7"],
                              "free": [moves((["body7"], shift("x"))), moves((["body7"], shift("y"))),
                                       moves((["body7"], turn("z", [5.0, 5.0, 10.0])))]}},
                  cond("symmetry", corner),
                  {"op": "run", "label": "held", "study": study(1), "h_mm": 2.5, "expect": {
                      "contacts": {"~body3|body7": {"normal_force_n": {"value": 1000.0, "tol": {"rel": PATCH}},
                                                    "force_n": {"value": [0.0, 0.0, -1000.0],
                                                                "tol": {"abs_of_norm": PATCH}}}}}}],
        "expect_text": (
            "A steel block 10 x 10 x 10 mm (body7) on a steel plate 30 x 30 x 5 mm (body3, bottom held) at the "
            "plate's corner, 1000 N down on the block's top, contact. Without more supports the block's "
            "translations along x and y and its rotation about z are free whatever the load (section 11.6, the "
            "check looks at supports and contacts only): refused before the solve with CAD_STRUCTURE_ANCHOR, reason "
            "contact_free, bodies [body7], free three entries in the form {moves: [{bodies, motion}]}, each naming "
            "body7 alone: the translation along x, the translation along y and the rotation about z through the "
            "block's centroid (5, 5, 10) mm, as version 11 section 9 writes a motion. With symmetry on the two planes x = 0 and y = 0 (both bodies' faces "
            "there) it is held and solves: normal_force_n 1000 N and force_n (0, 0, -1000) N on body3 (1e-9)."),
    })

    # CT8: pulled up
    cases.append({
        "id": "CT8", "criteria": [5], "status": "wired",
        "title": "A block held only through the contact, pulled up: contact_lifts with the translation along z",
        "start": "block_on_plate",
        "steps": [material("body3", "steel"), material("body7", "steel"), cond("fixed", [face("start")]),
                  cond("symmetry", corner), cond("force", [upper("end")], fx=0, fy=0, fz=1000.0),
                  contact("body3", "body7"),
                  {"op": "refused", "label": "lifts", "study": study(1), "h_mm": 2.5, "code": "CAD_STRUCTURE",
                   "when": "before_solve",
                   "params": lifts(["body7"]), "certificate": CERTIFICATE}],
        "expect_text": (
            "CT7's block held by the two symmetry planes, 1000 N up on its top. The holding check passes (every "
            "contact point counted as pressing holds z); the balance before the solve does not: over the one "
            "motion the supports leave free, the translation along z, no pressure that is not negative balances a "
            "load that pulls the block off (section 11.6). Refused before the solve with CAD_STRUCTURE, reason "
            "contact_lifts, bodies [body7], free one entry naming body7, one_way true. The entry's motion is checked "
            "as a certificate, as in CT15 and CT17: only body7 moves, the load does positive work along it, it "
            "closes no vertex of the contact and moves no support (each within 1e-9); here that is the translation "
            "along z, the one motion the planes leave."),
    })

    # CT9a and CT9b: the other study kinds (section 11.4)
    def conductor(body):
        return {"op": "set_material", "body": body, **MATERIALS["steel"], "thermal_conductivity": 50.0,
                "specific_heat": 490.0, "electrical_conductivity": 5e6, "thermal_expansion": 1.2e-5}
    hot = [conductor("body3"), conductor("body7"), cond("fixed_temperature", [face("start")], kelvin=300.0),
           cond("heat_flux", [upper("end")], flux=1e4), cond("potential", [face("start")], volts=0.0),
           cond("potential", [upper("end")], volts=0.01)]
    clock = {"end_s": 10.0, "steps": 10, "save_every": 1}
    heat = {"id": "heat", "kind": "transient_heat", "initial_kelvin": 300.0, "time": clock}
    same = ("every value, field and surface bit for bit, the mesh key included; the embedded document, the run ID and "
            "the times excluded")
    kinds = [("steady_heat", None), ("transient_heat", {"kind": "transient_heat", "initial_kelvin": 300.0,
                                                        "time": clock}),
             ("electric", {"kind": "electric"}),
             ("joule", {"kind": "joule", "initial_kelvin": 300.0, "time": clock})]
    cases.append({
        "id": "CT9a", "criteria": [6], "status": "wired",
        "title": "Heat, electric and Joule runs pass heat and current through a contact pair as through a bonded pair",
        "start": "stack",
        "steps": hot + [{"op": "records_equal", "label": label, "study": kind, "h_mm": 2.5,
                         "interfaces": [contact("body3", "body7"), state("body3", "body7", "bonded")],
                         "compare": same,
                         "expect": {"state_named": {"~body3|body7": "bonded",
                                                    "where": "wherever the record names the pair's state"}}}
                        for label, kind in kinds],
        "expect_text": (
            "CT1's blocks, steel with a thermal conductivity of 50 W/(m K), a specific heat of 490 J/(kg K) and an "
            "electrical conductivity of 5 MS/m; body3's bottom at 300 K and 0 V, 10 kW/m2 into body7's top and "
            "0.01 V on it, so that heat and current cross the pair. The steady heat run of version 6 (no study), a "
            "transient_heat study, an electric study and a joule study (10 s in 10 steps where timed), each run at "
            "h 2.5 mm with the pair in contact and again with the same document's pair bonded: each record equals "
            "the bonded one bit for bit, the mesh key included (section 11.2: the key is that of the state solved), "
            "the embedded document, the run ID and the times excluded; where a record names the pair's state it "
            "names bonded (section 11.4). No contact key and no contact warning in these records."),
    })
    thermo = {"kind": "thermo_structural", "reference_kelvin": 300.0, "heat": "heat"}
    # CT1's supports with each body's side symmetry its own condition: a study whose bodies leave body7 out must not
    # meet a condition with faces on both bodies (version 16 section 18.4)
    apart = [cond("symmetry", LOW_SIDES), cond("symmetry", UP_SIDES), cond("fixed", [face("start")])]
    point = {"kind": "sweep", "study": "the structural study of the run",
             "parameter": {"kind": "condition", "condition": "the pressure condition's ID", "key": "pa"},
             "values": [5e6, 1e7]}
    cases.append({
        "id": "CT9b", "criteria": [6], "status": "wired",
        "title": "A contact pair in modes (separated), thermo_structural (refused before any solve) and a sweep",
        "start": "stack",
        "steps": [conductor("body3"), conductor("body7"), cond("fixed", [face("start")]), cond("fixed", [upper("end")]),
                  {"op": "records_equal", "label": "modes", "study": {"kind": "modes", "count": 3,
                                                                      "element_order": 1},
                   "h_mm": 2.5, "interfaces": [contact("body3", "body7"), state("body3", "body7", "separated")],
                   "compare": same, "expect": {"state_named": {"~body3|body7": "separated",
                                                               "where": "wherever the record names the pair's "
                                                                        "state"}}},
                  {"op": "start", "fixture": "stack"}, *hot, *apart,
                  {"op": "refused", "label": "thermo", "interface": contact("body3", "body7"), "study": thermo,
                   "also_studies": [heat], "h_mm": 2.5, "code": "CAD_STRUCTURE",
                   "params": {"reason": "contact_kind", "pairs": ["~body3|body7"]},
                   "when": "before_any_solve", "no_record": True},
                  {"op": "records_equal", "label": "heat_beside", "study": heat,
                   "also_studies": [thermo], "h_mm": 2.5,
                   "interfaces": [contact("body3", "body7"), state("body3", "body7", "bonded")], "compare": same},
                  {"op": "records_equal", "label": "thermo_one_side", "study": {**thermo, "bodies": ["body3"]},
                   "also_studies": [heat], "h_mm": 2.5,
                   "interfaces": [contact("body3", "body7"), state("body3", "body7", "bonded")], "compare": same},
                  {"op": "start", "fixture": "stack"}, material("body3", "steel"), material("body7", "steel"),
                  *holding, cond("pressure", [upper("end")], pa=1e7),
                  {"op": "sweep", "label": "sweep", "interface": contact("body3", "body7"), "study": study(1),
                   "sweep": point, "h_mm": 2.5,
                   "expect": {"each_point": "equals the single run of the structural study with the value written "
                                            "to the pressure, " + same,
                              "point_1e7": uniform_expect(stack, 1e7, 100.0, "lower", "~body3|body7")}}],
        "expect_text": (
            "On CT1's blocks. Modes: each block held by its own support (body3's bottom, body7's top), a modes study "
            "of 3 modes at order 1, h 2.5 mm: the record with the pair in contact equals that of the same document "
            "with the pair separated bit for bit (section 11.4), the mesh key included, the embedded document, the "
            "run ID and the times excluded. thermo_structural: CT9a's heat conditions and CT1's supports (each "
            "body's side symmetry its own condition, so that no condition spans a body the study leaves out), a "
            "transient_heat study 'heat' and a thermo_structural study over it (reference 300 K): the "
            "thermo_structural study is refused with CAD_STRUCTURE, reason contact_kind, pairs [~body3|body7], before any solve, its heat "
            "part included (no record, nothing solved); the heat study of the same document runs and equals the "
            "bonded document's record; the thermo_structural study with bodies [body3], which leaves out one side of "
            "the pair, runs as today: its record equals the bonded document's (version 16 section 18.2 frees the "
            "face of a left-out body either way). Sweep: CT1's structural study at order 1 swept over the pressure, "
            "5 and 10 MPa: each point equals the single run with that pressure bit for bit but for the embedded "
            "document, the run ID and the times, and the 10 MPa point meets CT1's values at 1e-9."),
    })

    # CT10: nothing changes without a contact entry
    cases.append({
        "id": "CT10", "criteria": [6], "status": "registered",
        "title": "Documents without a contact entry give every record bit for bit as before section 11",
        "start": None,
        "steps": [{"op": "records_unchanged", "corpora": [
            "cad_structure_cases.json", "cad_physics_cases.json", "cad_assembly_cases.json", "cad_coupling_cases.json",
            "cad_modes_cases.json"], "before": "the main commit the contact solve starts from",
            "compare": "every record's values, field and surface, bit for bit; the embedded document, the run ID "
                       "and the times excluded"}],
        "expect_text": (
            "Every wired case of the structural, physics, assembly, coupling and modes corpora is run on the main "
            "commit the contact solve starts from and on the contact build, with the same worker and mesher; every "
            "record's values, field and surface are equal bit for bit (section 11.3), the run ID and times excluded."),
    })

    # CT11: an assembly of two instances, one turned
    cases.append({
        "id": "CT11", "criteria": [1, 7], "status": "wired",
        "title": "Two instances of one block stacked in contact in an assembly, the upper turned: as CT1",
        "parts": {"partdef1": "block"},
        "steps": [{"op": "add_instance", "instance": "inst1", "part": "partdef1"},
                  {"op": "add_instance", "instance": "inst2", "part": "partdef1",
                   "placement": {"translation": [10, 0, 5], "rotation": {"axis": [0, 0, 1], "angle": 90}}},
                  {"op": "add_constraint", "constraint": {"id": "ac5", "kind": "fixed", "instance": "inst1"}},
                  {"op": "add_constraint", "constraint": {"id": "ac6", "kind": "fixed", "instance": "inst2"}},
                  {"op": "set_body", "body": "partdef1:body3", "thermal_conductivity": 10.0, **MATERIALS["steel"]},
                  cond("symmetry", [f"{i}:{f}" for i in ("inst1", "inst2") for f in LOW_SIDES]),
                  cond("fixed", ["inst1:" + face("start")]), cond("pressure", ["inst2:" + face("end")], pa=1e7),
                  {"op": "set_interface", "bodies": ["inst1:body3", "inst2:body3"], "state": "contact"}]
        + [{"op": "run", "label": f"o{order}", "study": study(order), "h_mm": 2.5,
            "expect": {**uniform_expect(stack, 1e7, 100.0, "lower", "~inst1:body3|inst2:body3"),
                       **faces_expect("~inst1:body3|inst2:body3")}} for order in (1, 2)],
        "expect_text": (
            "An assembly of one part, a 10 x 10 x 5 mm steel block, placed twice: inst1 at the origin and inst2 "
            "turned 90 degrees about z and moved by (10, 0, 5) mm, so that it lies exactly on inst1 with its faces "
            "renamed by the turn. A contact between inst1:body3 and inst2:body3 (instance-qualified IDs, section "
            "11.2), the side faces of both held by symmetry, inst1's bottom held, 10 MPa on inst2's top: CT1's "
            "values at both orders, gated at 1e-9, with the tag of the qualified IDs." + FACES_TEXT),
    })

    # CT12: the refusals
    cases.append({
        "id": "CT12", "criteria": [8], "status": "wired",
        "title": "The refusals of sections 11.2 and 11.9: code, path and params",
        "start": "stack",
        "steps": [material("body3", "steel"), material("body7", "steel"), *holding,
                  cond("pressure", [upper("end")], pa=1e7)]
        + [{"op": "refused", **r} for r in [
            {"interface": {"op": "set_interface", "bodies": ["body3", "body7"], "state": "sliding"},
             "study": study(1), "h_mm": 2.5, "code": "CAD_SCHEMA", "path": "/interfaces/0/state",
             "why": "a state that is not a value of the grammar"},
            {"interface": contact("body3", "body7"), "document_version": 16, "study": {"kind": "structural"},
             "h_mm": 2.5, "code": "CAD_SCHEMA", "path": "/interfaces/0/state",
             "why": "contact in a version 16 document"}]]
        # the thermo_structural refusal on a document a thermo_structural study can run but for the pair: CT9a's
        # heat conditions and conductors, so that no earlier check (the heat supports) answers first
        + [{"op": "start", "fixture": "stack"}, *hot, *holding,
           {"op": "refused", "interface": contact("body3", "body7"),
            "study": {"kind": "thermo_structural", "reference_kelvin": 300.0}, "h_mm": 2.5, "code": "CAD_STRUCTURE",
            "params": {"reason": "contact_kind", "pairs": ["~body3|body7"]}, "why": "a thermo_structural study with a contact pair (section 11.4)"}]
        # the memory of section 11.10 on CT1's blocks at h 0.6 mm: order 2 factored, iterated, refused without PyAMG;
        # order 1 a run that fits solves
        + [{"op": "start", "fixture": "stack"}, material("body3", "steel"), material("body7", "steel"), *holding,
           cond("pressure", [upper("end")], pa=1e7),
           {"op": "run", "label": "direct", "interface": contact("body3", "body7"), "study": study(2),
            "h_mm": MEMORY12["h_mm"], "env": {"OPENPHYSICS_CAD_MEMORY_LIMIT_MB": str(MEMORY12["direct_mb"])},
            "expect": {**uniform_expect(stack, 1e7, 100.0, "lower", "~body3|body7"),
                       "solver": {"value": {"preconditioner": None, "iterations": 0, "factorized": True}}}},
           {"op": "run", "label": "iterative", "interface": contact("body3", "body7"), "study": study(2),
            "h_mm": MEMORY12["h_mm"], "env": {"OPENPHYSICS_CAD_MEMORY_LIMIT_MB": str(MEMORY12["iterative_mb"])},
            "expect": {"solver": {"value": {"preconditioner": "amg", "iterations": "> 0", "factorized": False}},
                       "contacts": {"~body3|body7": {"normal_force_n": {"value": 1000.0, "tol": {"rel": 1e-8}}}}}},
           {"op": "compare_runs", "labels": ["direct", "iterative"], "field": "displacement",
            "tol": {"abs_of_max": 1e-8}},
           {"op": "refused", "label": "no_pyamg", "interface": contact("body3", "body7"), "study": study(2),
            "h_mm": MEMORY12["h_mm"], "env": {"OPENPHYSICS_CAD_MEMORY_LIMIT_MB": str(MEMORY12["iterative_mb"])},
            "without": ["pyamg"], "code": "CAD_STRUCTURE",
            "params": {"reason": "contact_memory", "unknowns": "> 0", "contact_vertices": "> 0", "need_mb": "> limit_mb",
                       "limit_mb": "as set", "element_order": 2, "direct_mb": "> limit_mb", "iterative": "unavailable"},
            "why": "order 2 without PyAMG where the factor does not fit (section 11.10)"},
           {"op": "run", "label": "fits_o1", "interface": contact("body3", "body7"), "study": study(1),
            "h_mm": MEMORY12["h_mm"], "env": {"OPENPHYSICS_CAD_MEMORY_LIMIT_MB": str(MEMORY12["fits_o1_mb"])},
            "expect": uniform_expect(stack, 1e7, 100.0, "lower", "~body3|body7")}],
        "expect_text": (
            "On CT1's document: a state 'sliding' is refused with CAD_SCHEMA at /interfaces/0/state; so is "
            "'contact' in a version 16 document; a thermo_structural study with the contact pair with CAD_STRUCTURE, "
            "reason contact_kind, pairs [~body3|body7] (on CT1's blocks with CT9a's conductors and heat conditions, so that the study "
            "could run but for the pair); a run whose memory count is above its limit with contact_memory and its params, the "
            "memory of section 11.10 below. " + MEMORY12["text"] + " "
            "contact_free and contact_lifts are CT7's and CT8's (and CT5's, CT15's, CT16's and CT17's), "
            "contact_unfixed CT17's. contact_settle and the record "
            "check (reason contact) are the engine's and the server's own failures and are not made to happen here; "
            "their tests are theirs."),
    })

    # CT13: an imported STEP pair at order 2
    cases.append({
        "id": "CT13", "criteria": [4], "status": "wired",
        "title": "An imported two-layer strip with its layers in contact at order 2: against the independent code",
        "start": "step:truck_two_layer_strip.step",
        "bodies": ["post", "lower", "upper"],
        "steps": [material("body0", "steel"), material("body1", "steel"), material("body2", "steel"),
                  cond("symmetry", ["the planar faces of lower and upper at x = 0"]),
                  cond("symmetry", ["the planar faces of lower and upper at y = 0"]),
                  cond("displacement", ["the planar face of post at z = -0.2"], dz=0),
                  cond("pressure", ["the planar face of upper at z = 2"], pa=1e6),
                  contact("body1", "body2"),
                  {"op": "run", "label": "o2", "study": study(2), "h_mm": 0.5, "expect": {
                      "contacts": {"~body1|body2": {"normal_force_n": {"value": "1 MPa times the area of the face "
                                                                                "the pressure is on",
                                                                       "tol": {"rel": PATCH}}}}}},
                  {"op": "same_mesh_contact_reference", "label": "o2", "reference": "cad_contact_reference.solve",
                   "expect": {"max_displacement_mm": {"tol": {"rel": 1e-3}},
                              "area_mm2": {"tol": {"abs": "one ring, as CT6"}},
                              "pressing_vertices": {"differ_only_within": "one slave triangle of the reference's "
                                                                          "pressing set's boundary"},
                              "if_mesh_not_whole": "not_compared"}}],
        "expect_text": (
            "tests/simcase/data/cad_step/truck_two_layer_strip.step imported (a quarter strip 20 x 2.5 mm, two 1 mm "
            "layers on a post), all steel, the layers in contact (lower the slave), symmetry on x = 0 and y = 0, the "
            "post's bottom held in z, 1 MPa on the upper layer's top; order 2 at h 0.5 mm. The contact's force is the "
            "pressure's (1e-9). The record's mesh solved again by cad_contact_reference.py: the largest displacement "
            "within 1e-3, the area within one ring and the pressing vertices differing only next to the reference's "
            "boundary. The 1e-3 follows CT14's rule (about a seventh of the reference's own change from h to h/2, "
            "no finer than 1e-3): measured at order 2 on the worker's meshes of this file, the reference's largest "
            "displacement is 0.5978756 mm at h 1 mm and 0.5981988 mm at h 0.5 mm (5.4e-4 apart; the force 50 N, "
            "372 of 403 slave vertices pressing at h 0.5 mm), so the floor decides. The pair is h 1 to h 0.5, not "
            "h 0.5 to h 0.25: at h 0.25 mm the reference's direct solver (SuperLU) did not fit in 12 GB, and the "
            "coarser pair changes at least as much. Faces are named in words and "
            "found on the replayed model by the runner (the imported faces have no sketch names)."),
    })

    # CT14: held by own supports as well
    top_d = O.stack_under_pressure(stack, 1e7)[1]
    p14, _ = O.stack_under_displacement(stack, top_d)
    cases.append({
        "id": "CT14", "criteria": [5], "status": "wired",
        "title": "Every group also held by its own supports: the answer of a solve that counts only the supports",
        "start": "stack",
        "steps": [material("body3", "steel"), material("body7", "steel"), *holding,
                  cond("displacement", [upper("end")], dz=top_d * 1e3),
                  {"op": "run", "label": "stack", "interface": contact("body3", "body7"), "study": study(1),
                   "h_mm": 2.5, "expect": uniform_expect(stack, p14, 100.0, "lower", "~body3|body7")},
                  {"op": "start", "fixture": "tee_e6"}]
        + tee_steps(cond("displacement", [boss_top], dz=-0.001))
        + [{"op": "run", "label": "tee", "interface": contact("body3", "body7"), "study": study(1), "h_mm": 2.0,
            "expect": {}},
           {"op": "same_mesh_contact_reference", "label": "tee", "reference": "cad_contact_reference.solve",
            "expect": {"max_displacement_mm": {"tol": {"rel": 1e-3}},
                       "normal_force_n": {"tol": {"rel": 1e-2}},
                       "area_mm2": {"tol": {"abs": "one ring, as CT6"}}, "if_mesh_not_whole": "not_compared"}}],
        "expect_text": (
            f"CT1's stack with body7's top moved by dz = {top_d * 1e6:.5f} um (CT1's top displacement) instead of "
            "the pressure, so that each body is held by its own supports: the pressure is then 10 MPa, everything "
            "as CT1 (1e-9). And CT6's T with its boss's top moved by dz = -0.001 mm besides dx = dy = 0 on the cap: "
            "held by its own supports, it is compared with the independent code on the same mesh: section 11.6's "
            "same answer where the supports hold every group. The tolerances are about a seventh of that code's "
            "own change from h 2 mm to h 1 mm, and no finer than 1e-3: at order 1 on the worker's meshes its "
            "largest displacement is 1.010382e-3 mm and then 1.008317e-3 mm (0.2 %), its force 575.62 N and then "
            "532.36 N (7.5 %). So the largest displacement within 1e-3 and the force within 1e-2 (the same "
            "discretization on the same mesh, by other code, differs by much less than a halving of the mesh), the "
            "area within one ring."),
    })

    # CT15: tipping, inside and outside the base
    cases.append({
        "id": "CT15", "criteria": [5], "status": "wired",
        "title": "A vertical force at e from the base's middle: statics inside the base, contact_lifts outside",
        "start": "tee_e6",
        "steps": tee_steps(cond("force", [boss_top], fx=0, fy=0, fz=-1000.0))
        + [{"op": "run", "label": "inside", "interface": contact("body3", "body7"), "study": study(1), "h_mm": 2.0,
            "expect": {"contacts": {"~body3|body7": {"normal_force_n": {"value": 1000.0, "tol": {"rel": PATCH}}}},
                       "centre_of_pressure_x_mm": {"measure": "as CT6", "value": 26.0,
                                                   "tol": {"abs": "the largest edge of the contact's slave "
                                                                  "triangles"}},
                       "reported": ["pressing_vertices", "area_mm2", "max_gap_mm"]}},
           {"op": "start", "fixture": "tee_e12"}]
        + tee_steps(cond("force", [boss_top], fx=0, fy=0, fz=-1000.0))
        + [{"op": "refused", "label": "outside", "interface": contact("body3", "body7"), "study": study(1),
            "h_mm": 2.0, "code": "CAD_STRUCTURE", "when": "before_solve",
            "params": lifts(["body7"]), "certificate": CERTIFICATE}],
        "expect_text": (
            tee_text + "1000 N down on the boss, once with its centre at e = 6 mm from the middle of the base "
            "(half-width a = 10 mm) and once at e = 12 mm, beyond the base. Inside: the run solves, the contact's "
            "force is 1000 N (1e-9) with its centre at e (from field.contacts, within one edge), part of the contact "
            "may lift (reported). Outside: no equilibrium, found before the solve by the balance of section 11.6: "
            "refused with CAD_STRUCTURE, reason contact_lifts, bodies [body7], free one entry naming body7, "
            "one_way true. The balance's certificate is not unique (any tipping that lifts the base and keeps the "
            "cap's top in its plane, a slight tilt about x included), so its motion is checked by what makes it a "
            "certificate, not by its axis: only body7 moves, the load does positive work along it, it closes no "
            "vertex of the contact and moves no support, each within 1e-9."),
    })

    # CT16: groups held through each other, or only seeming to be
    def sides(body, feature, sketch, pre):
        return [f"{body}/{feature}/{sketch}/side/{pre}{n}" for n in ("left", "right", "bottom", "top")]
    tower = [("body3", "extrude2", "sketch1", ""), ("body8", "extrude6", "sketch5", "b-"),
             ("body12", "extrude10", "sketch9", "c-"), ("body16", "extrude14", "sketch13", "d-")]
    tags16 = ["~body3|body8", "~body8|body12", "~body12|body16"]
    layers16 = [(0.005, m["steel"]["young_modulus"], m["steel"]["poisson_ratio"])] * 4

    def tower_expect():
        e = uniform_expect(layers16, 1e7, 100.0, "lower", tags16[0])
        e["contacts"] = {t: copy.deepcopy(e["contacts"][tags16[0]]) for t in tags16}
        return e
    cases.append({
        "id": "CT16", "criteria": [5], "status": "wired",
        "title": "Groups held only through each other: two blocks free along z together; a stack of three on a floor "
                 "held",
        "start": "stack",
        "steps": [material("body3", "steel"), material("body7", "steel"), cond("symmetry", LOW_SIDES + UP_SIDES),
                  cond("pressure", [upper("end")], pa=1e7),
                  {"op": "refused", "label": "two", "interface": contact("body3", "body7"), "study": study(1),
                   "h_mm": 2.5, "code": "CAD_STRUCTURE_ANCHOR", "when": "before_solve",
                   "params": {"reason": "contact_free", "bodies": ["body3", "body7"],
                              "free": [moves((["body3"], shift("z")), (["body7"], shift("z")))]}},
                  {"op": "start", "fixture": "three_stack"}]
        + [material(b, "steel") for b, _, _, _ in tower]
        + [cond("symmetry", [f for t in tower for f in sides(*t)]), cond("fixed", [face("start")]),
           cond("pressure", ["body16/extrude14/sketch13/end"], pa=1e7)]
        + [{"op": "run", "label": f"three-o{order}",
            "interfaces": [contact("body3", "body8"), contact("body8", "body12"), contact("body12", "body16")],
            "study": study(order), "h_mm": 2.5, "expect": tower_expect()} for order in (1, 2)],
        "expect_text": (
            "Two: CT1's blocks with their eight side faces held by symmetry and nothing else, no support along z, "
            "10 MPa on body7's top. Each block is held along z by the other's contact, yet the two move along z "
            "together: section 11.6 checks all groups at once and refuses before the solve with "
            "CAD_STRUCTURE_ANCHOR, reason contact_free, bodies [body3, body7], free one entry in which both groups "
            "move, body3 along z and body7 along z. Three: a floor (body3, 10 x 10 x 5 mm, its bottom held) with "
            "three 10 x 10 x 5 mm steel blocks stacked on it (body8, body12, body16), the sides of all four held by "
            "symmetry, each block in contact with the one below (the lower the slave), 10 MPa on the top; order 1 "
            "and 2 at h 2.5 mm. The upper blocks are held through the ones below and the run solves: the uniform "
            "state u_z = -p z / E_oed through all four layers, each contact's total force 1000 N, the load on the "
            "top, with 10 MPa at every slave vertex; exact, so gated at 1e-9 as CT1."),
    })

    # CT17: a block between walls, and beside one wall
    blk = "body12/extrude10/sketch9"
    floor17 = [material(b, "steel") for b in ("body3", "body8", "body12")]
    hold17 = [cond("fixed", [face("start")]), cond("symmetry", [f"{blk}/side/c-bottom", f"{blk}/side/c-top"])]
    down = cond("force", [f"{blk}/end"], fx=0, fy=0, fz=-1000.0)
    one_wall = [contact("body12", "body3"), contact("body12", "body8")]
    on_floor = {"normal_force_n": {"value": 1000.0, "tol": {"rel": PATCH}},
                "force_n": {"value": [0.0, 0.0, 1000.0], "tol": {"abs_of_norm": PATCH}}}
    cases.append({
        "id": "CT17", "criteria": [5], "status": "wired",
        "title": "A block between two walls is held though neither may press; beside one wall it is not: "
                 "contact_unfixed, contact_lifts, or solved",
        "start": "walls",
        "steps": [*floor17, material("body16", "steel"), *hold17, down,
                  {"op": "run", "label": "two_walls", "interfaces": [*one_wall, contact("body12", "body16")],
                   "study": study(1), "h_mm": 2.5, "expect": {
                       "contacts": {"~body3|body12": on_floor},
                       "walls_force_n": {"measure": "force_n of ~body8|body12 plus force_n of ~body12|body16",
                                         "value": [0.0, 0.0, 0.0], "tol": {"abs": PATCH * 1000.0}},
                       "reported": ["normal_force_n of each wall (zero or pressing)"]}},
                  {"op": "start", "fixture": "one_wall"}, *floor17, *hold17, down,
                  {"op": "refused", "label": "one_wall", "interfaces": one_wall, "study": study(1), "h_mm": 2.5,
                   "code": "CAD_STRUCTURE", "when": "after_solve",
                   "params": {"reason": "contact_unfixed", "bodies": ["body12"],
                              "free": [moves((["body12"], {"kind": "other", "rotation": [0.0, 0.0, 0.0],
                                                          "translation_mm": [1.0, 0.0, 0.0],
                                                          "centroid_mm": [15.0, 5.0, 10.0]}))], "one_way": True},
                   "params_tol": {**{f"free/0/moves/0/motion/{k}/{i}": {"abs": 1e-9} for k in ("rotation", "translation_mm")
                                     for i in range(3)},
                                  **{f"free/0/moves/0/motion/centroid_mm/{i}": {"abs": 1e-6} for i in range(3)}}},
                  {"op": "start", "fixture": "one_wall"}, *floor17, *hold17, down,
                  cond("force", [f"{blk}/side/c-right"], fx=100.0, fy=0, fz=0),
                  {"op": "refused", "label": "away", "interfaces": one_wall, "study": study(1), "h_mm": 2.5,
                   "code": "CAD_STRUCTURE", "when": "before_solve",
                   "params": lifts(["body12"]), "certificate": CERTIFICATE},
                  {"op": "start", "fixture": "one_wall"}, *floor17, *hold17, down,
                  cond("force", [f"{blk}/side/c-right"], fx=-100.0, fy=0, fz=0),
                  {"op": "run", "label": "toward", "interfaces": one_wall, "study": study(1), "h_mm": 2.5,
                   "expect": {"contacts": {
                       "~body3|body12": on_floor,
                       "~body8|body12": {"normal_force_n": {"value": 100.0, "tol": {"rel": PATCH}},
                                         "force_n": {"value": [100.0, 0.0, 0.0], "tol": {"abs_of_norm": PATCH}}}}}}],
        "expect_text": (
            "A steel floor 30 x 10 x 5 mm (body3, its bottom held) with two steel walls 5 x 10 x 10 mm standing on "
            "it at x = 0 to 5 (body8) and x = 25 to 30 (body16), bonded to it (no entry), and a steel block "
            "20 x 10 x 10 mm (body12) that fits exactly between them on the floor; the block's faces y = 0 and "
            "y = 10 held by symmetry; the block in contact with the floor and with each wall (the block the slave); "
            "1000 N down on its top; order 1 at h 2.5 mm. Between two walls: the run solves (section 11.6: moving "
            "the block toward either wall closes that wall's gap, so it is held whether or not a wall presses); "
            "the floor's force on the block is (0, 0, 1000) N and its normal force 1000 N (1e-9: nothing else "
            "carries z), the two walls' forces sum to zero within 1e-9 of 1000 N (nothing else carries x), each "
            "wall's normal force reported (zero or pressing). Beside one wall (body16 absent), pressed down only: "
            "after the solve nothing fixes the block along x, it can move away from the wall: refused with "
            "CAD_STRUCTURE, reason contact_unfixed, bodies [body12], free one entry, body12's translation away from the "
            "wall, +x (a one-way motion in contact_lifts's form, section 11.6: kind other, translation_mm (1, 0, 0) and "
            "rotation 0 within 1e-9, about its centroid_mm (15, 5, 10) mm within 1e-6 mm), one_way true. With 100 N more on the block's face x = 25 pushing it away from the wall: no pressure "
            "balances it, found before the solve: contact_lifts, bodies [body12], free one entry naming body12, "
            "one_way true, its motion checked as a certificate (only body12 moves, the load does positive work "
            "along it, it closes no vertex of the floor's or the wall's contact and moves no support, each within "
            "1e-9; any motion that takes the block off the wall without closing the floor is one). With the 100 N toward the wall: "
            "the run solves, the wall's force on the block is (100, 0, 0) N and the floor's (0, 0, 1000) N (1e-9)."),
    })
    # CT18: the contact solve stops itself at the run's time left
    cases.append({
        "id": "CT18", "criteria": [8], "status": "wired",
        "title": "A contact solve given less time than it needs stops itself between its solves: contact_time",
        "start": "stack",
        "steps": [material("body3", "steel"), material("body7", "steel"), *holding,
                  cond("pressure", [upper("end")], pa=1e7),
                  {"op": "refused", "label": "time", "interface": contact("body3", "body7"), "study": study(2),
                   "h_mm": MEMORY12["h_mm"], "env": {"OPENPHYSICS_CAD_MEMORY_LIMIT_MB": str(MEMORY12["iterative_mb"])},
                   "time_limit_s": 15, "code": "CAD_STRUCTURE",
                   "params": {"reason": "contact_time", "duration_s": "> 0", "sets": "> 0", "unknowns": "> 0"},
                   "duration_at_most_s": 15,
                   "if_solved": "not reached (a machine that solves it within the limit): reported as not run"}],
        "expect_text": (
            "CT12's iterated run (CT1's blocks at h 0.6 mm, order 2, 2,000 MB, the iteration's route) with the run's "
            "time limit set to 15 s by the runner (the study's time limit, a module setting of the server): the contact "
            "solve is given the time the run has left and stops itself between its solves (section 11.10), refused with "
            "CAD_STRUCTURE, reason contact_time, duration_s above 0 and at most 15, sets at least 1 and unknowns above "
            "0 (on the server's 77eb876a0f, measured: 6.1 s, 2 sets, 120,901 unknowns), not with CAD_RUN_TIMEOUT. A "
            "machine fast enough to finish within 15 s does not reach the refusal; the step is then reported as not "
            "run, never as passed."),
    })

    # CT19 to CT24: pairs that touch on faces of more than one kind, two places, a cone, and entries that the server
    # refuses or leaves unsolved (the coordinator's list, 2027-01-01, registered before the fix)
    def seated(body, faces):
        return [face(f, body, "revolve2" if body == "body3" else "revolve5", "sketch1" if body == "body3" else
                     "sketch4") for f in faces]

    def statics(tag, loaded, axis, support):
        return {"contact_force_balances_load": {"tag": tag, "body": loaded, "axis": axis, "tol": {"rel": PATCH}},
                "reaction_balances_load": {"support": support, "axis": axis, "tol": {"rel": PATCH}}}

    def reference(label, g, extra=None):
        order = int(label[1])
        return {"op": "same_mesh_contact_reference", "label": label, "reference": "cad_contact_reference.solve",
                "expect": {"normal_force_n": {"tol": {"rel": g["normal_force_tol"]}},
                           "max_overlap_mm": {"tol": {"rel": g["overlap_tol"][order]}},
                           "force_n": {"tol": {"abs_of_norm": g["force_tol"]}},
                           "area_mm2": {"tol": {"abs": "one ring"}},
                           "pressing_vertices": {"differ_only_within": "one slave triangle of the boundary between "
                                                                      "the reference's pressing and open vertices"},
                           **(extra or {}), "if_mesh_not_whole": "not_compared"}}

    def reference25(label, order, g, true_normal=False):
        return {"op": "same_mesh_contact_reference", "label": label, "reference": "cad_contact_reference.solve",
                **({"contact_normal": "surfaces"} if true_normal else {}),
                "expect": {"normal_force_n": {"tol": {"rel": g["normal_force_tol"][order]}},
                           "max_overlap_mm": {"tol": {"rel": g["overlap_tol"][order]}},
                           "force_n": {"tol": {"abs_of_norm": g["force_tol"][order]}},
                           "area_mm2": {"tol": {"abs": "one ring"}},
                           "pressing_vertices": {"differ_only_within": "one slave triangle of the boundary between "
                                                                      "the reference's pressing and open vertices"},
                           "if_mesh_not_whole": "not_compared"}}

    g19, g20, g21 = MEASURED22["CT19"], MEASURED22["CT20"], MEASURED22["CT21"]
    # CT19: a pin in a blind hole, touching its wall (a cylinder) and its bottom (a plane) as one pair
    pin = seated("body6", ["start", "end"])
    cup = seated("body3", ["start", "end"])
    steps19 = [material("body3", "steel"), material("body6", "steel"), cond("symmetry", cup), cond("symmetry", pin),
               cond("fixed", seated("body3", ["side/e0"])), cond("pressure", seated("body6", ["side/q-e2"]), pa=1e7)]
    for order in (1, 2):
        steps19 += [{"op": "run", "label": f"o{order}", "interface": contact("body6", "body3"), "study": study(order),
                     "h_mm": 2.5, "surfaces": [cylinder([0, 0, 0], [0, 1, 0], 10)], "expect": {**statics("~body3|body6", "body6", 1, "fixed"),
                                             "warnings": {"includes": ["W-CONTACT-P1-CURVED"]} if order == 1 else
                                             {"excludes": ["W-CONTACT-P1-CURVED"]}}},
                    reference(f"o{order}", g19)]
    cases.append({
        "id": "CT19", "criteria": [2, 4], "status": "wired",
        "title": "A pin in a blind hole, touching its wall and its bottom: statics and the independent code",
        "start": "pin_in_hole", "steps": steps19, "expect_text": g19["text"]})

    # CT20: one pair touching in two places, two pins in two holes
    steps20 = [material("body3", "steel"), material("body10", "steel"), cond("fixed", [face("start")]),
               cond("pressure", ["body10/extrude9/sketch8/end"], pa=1e6)]
    for order in (1, 2):
        steps20 += [{"op": "run", "label": f"o{order}", "interface": contact("body10", "body3"),
                     "study": study(order), "h_mm": 2.0,
                     "surfaces": [cylinder([10, 6, 0], [0, 0, 1], 4), cylinder([30, 6, 0], [0, 0, 1], 4)],
                     "expect": {**statics("~body10|body3", "body10", 2, "fixed"),
                                "contact_moment_balances_load": {"tag": "~body10|body3", "body": "body10",
                                                                 "about_mm": [20.0, 6.0, 19.0],
                                                                 "tol": "the bend bound of every_contact_run"}}},
                    reference(f"o{order}", g20, {"shares_n": {"split": {"axis": 0, "at_mm": 20.0}, "component": 2,
                                                             "tol": {"rel": g20["share_tol"]}}})]
    cases.append({
        "id": "CT20", "criteria": [2, 4], "status": "wired",
        "title": "Two parallel pins of one body in two holes of another: one pair touching in two places",
        "start": "two_pins", "steps": steps20, "expect_text": g20["text"]})

    # CT21: a stepped pin, one pair over two cylinders and two planes
    steps21 = [material("body3", "steel"), material("body6", "steel"), cond("symmetry", cup), cond("symmetry", pin),
               cond("fixed", seated("body3", ["side/e0"])), cond("pressure", seated("body6", ["side/q-e4"]), pa=1e7)]
    for order in (1, 2):
        steps21 += [{"op": "run", "label": f"o{order}", "interface": contact("body6", "body3"), "study": study(order),
                     "h_mm": 2.5, "surfaces": [cylinder([0, 0, 0], [0, 1, 0], 5), cylinder([0, 0, 0], [0, 1, 0], 10)], "expect": statics("~body3|body6", "body6", 1, "fixed")},
                    reference(f"o{order}", g21)]
    cases.append({
        "id": "CT21", "criteria": [2, 4], "status": "wired",
        "title": "A stepped pin in a stepped hole: one pair over two cylinders, a shoulder and a bottom",
        "start": "stepped_pin", "steps": steps21, "expect_text": g21["text"]})

    # CT22: a contact entry between two bodies of one bonded group
    cases.append({
        "id": "CT22", "criteria": [8], "status": "wired",
        "title": "A contact entry between two bodies bonded into one group: refused before the mesh",
        "start": "one_wall",
        "steps": [material("body3", "steel"), material("body8", "steel"), material("body12", "steel"),
                  cond("fixed", [face("start")]), cond("pressure", ["body12/extrude10/sketch9/end"], pa=1e6),
                  {"op": "refused", "label": "same_group", "interface": contact("body8", "body12"),
                   "study": study(1), "h_mm": 2.5, "code": "CAD_STRUCTURE", "when": "before_solve",
                   "params_reason": "contact_same_group",
                   "params_name": {"pair": ["body8", "body12"], "bodies": ["body8", "body12"]}}],
        "expect_text": (
            "CT17's floor (body3) with one wall (body8) and the block beside it (body12), both standing on the floor "
            "and so bonded to it (no entry between them and the floor): the wall and the block are one group through "
            "the floor. A contact entry between the wall and the block cannot hold them apart, since the floor joins "
            "them, so the run is refused before the mesh with CAD_STRUCTURE, reason contact_same_group, its params "
            "naming the pair's tag and both bodies. The floor held at its bottom and 1 MPa on the block's top, so that "
            "the run would otherwise solve.")})

    # CT23: a small cone at order 1, too few mesh points on the face to fit its surface
    cone_faces = ("body6", "revolve5", "sketch4")
    steps23 = [material("body3", "steel"), material("body6", "steel"), cond("fixed", seated("body3", ["side/e0"])),
               cond("displacement", seated("body6", ["start"]), dx=0, dz=0),
               cond("pressure", [face("side/q-e1", *cone_faces)], pa=1e7),
               {"op": "run", "label": "o1", "interface": contact("body6", "body3"), "study": study(1), "h_mm": 5.0,
                "surfaces": [cone([0, 2, 0], [0, 1, 0], math.degrees(math.atan(2.0)))],
                "expect": {**statics("~body3|body6", "body6", 1, "fixed"),
                           "warnings": {"includes": ["W-CONTACT-P1-CURVED"]}}},
               {"op": "start", "fixture": "cone_ring"}, material("body3", "steel"), material("body6", "steel"),
               cond("fixed", ["body6/revolve5/sketch4/side/e-right", "body3/revolve2/sketch1/side/top"]),
               cond("pressure", ["body3/revolve2/sketch1/side/bottom"], pa=1e6),
               {"op": "run", "label": "review", "interface": contact("body3", "body6"), "study": study(1),
                "h_mm": 5.0,
                "surfaces": [cone([0, 20, 0], [0, -1, 0], math.degrees(math.atan(0.5)))],
                "expect": {"reaction_balances_load": {"support": "fixed", "axis": 1, "tol": {"rel": PATCH}},
                           "warnings": {"includes": ["W-CONTACT-P1-CURVED"]}}}]
    cases.append({
        "id": "CT23", "criteria": [2], "status": "wired",
        "title": "A small cone seated in a cone at order 1 and h 5 mm: it solves, with W-CONTACT-P1-CURVED",
        "start": "small_cone", "steps": steps23,
        "expect_text": (
            "A cone (body6: the triangle (0, 2), (4, 4), (0, 4) mm in (r, y)) seated in a conical seat (body3: (0, "
            "0), (6, 0), (6, 4), (4, 4), (0, 2)), both revolved 10 degrees about y: the conical faces touch, 2 mm "
            "high, in contact (the cone the slave); the seat's bottom held, the cone's cut plane on z = 0 held by dx "
            "= dz = 0 (the other cut plane is not normal to an axis, so no symmetry can be put on it; this leaves the "
            "cone free only along y, where the contact holds it), 10 MPa on the cone's top; order 1 at h 5 mm, larger "
            "than the part, so the conical face has only its corners as mesh points and its surface cannot be fitted "
            "to them. It must still solve (not end in CAD_HEAT or any other refusal): the true normal comes from the "
            "face's surface (section 11.5), and the record carries W-CONTACT-P1-CURVED. Statics: dx = dz = 0 takes no "
            "force along y, so the contact's force on the cone along y equals the load on it, and the seat's bottom "
            "reaction along y equals the total load, each within 1e-9. The cone's closed form (apex (0, 2, 0) mm, "
            "axis +y, half angle atan 2) bounds every_contact_run's force check, and its check with the true normal "
            "takes the cone's true normal, which the server takes from the worker's exact surface whatever the mesh "
            "(section 11.5). Registered first with the triangles' normals in that check (normal: triangles), when "
            "section 11.5 gave a face with too few points for its fit its triangles' normals. And the document in "
            "which the review saw the run end in CAD_HEAT ('too few points for a cone'): core_in_tube's sketches as "
            "(0, 0), (10, 0), (9, 2), (0, 2) (body3) and (10, 0), (20, 0), (20, 2), (9, 2) (body6), revolved 10 "
            "degrees, their slanted faces (a cone) in contact (body3 the slave), body6's outer face and body3's top "
            "held, 1 MPa on body3's bottom, order 1 at h 5 mm. On the server f3822c5da2 it ends in CAD_HEAT at r2 = 9 "
            "and 9.5 mm and solves at r2 = 8 mm (h 5 to 50 mm), so 9 mm is registered. It must solve, with "
            "W-CONTACT-P1-CURVED, the held faces' reaction along y equal to the load within 1e-9, and "
            "every_contact_run's checks (the cone's apex (0, 20, 0) mm, axis -y, half angle atan 0.5).")})

    # CT24: a contact entry between two bodies that do not touch
    cases.append({
        "id": "CT24", "criteria": [6], "status": "wired",
        "title": "A contact entry between two bodies that do not touch: the run solves as without it",
        "start": "gap_stack",
        "steps": [material("body3", "steel"), material("body7", "steel"), cond("fixed", [face("start")]),
                  cond("pressure", [face("end")], pa=1e6), cond("fixed", [upper("end")]),
                  cond("pressure", [upper("start")], pa=1e6),
                  {"op": "records_equal", "label": "apart", "study": study(1), "h_mm": 2.5,
                   "interfaces": [contact("body3", "body7"), state("body3", "body7", "bonded")],
                   "compare": "bit for bit, the embedded document, the run ID and the times excluded"}],
        "expect_text": (
            "CT1's blocks with body7 1 mm above body3 (z 6 to 11 mm): nothing touches. Each is held on its own "
            "(body3's bottom, body7's top) and pressed by 1 MPa on its face toward the gap. With a contact entry "
            "between them the run solves, and its record equals that of the same document without the entry bit "
            "for bit, the mesh key included, the embedded document, the run ID and the times excluded: a pair that "
            "does not touch has no contact area, no values.contacts entry and no effect (section 11.8).")})


    # CT25 to CT27 (the second review, 2027-01-01, registered before the fix): shallow curved faces under a pressure
    # that varies along them, elements curved at order 2, and a pair with one body left out of the study
    g25 = MEASURED25
    piece = ("body6", "revolve5", "sketch4")
    arc_steps = []
    for fixture, radius, width, order, hs in (("arc_r50", 50.0, 10.0, 1, (2.0, 1.0)),
                                              ("arc_r200", 200.0, 20.0, 2, (2.0, 1.0))):
        half = width / radius / 2
        arc_steps += [{"op": "start", "fixture": fixture}, material("body3", "steel"), material("body6", "steel"),
                      cond("fixed", [face("side/e3", "body3", "revolve2", "sketch1")]),
                      cond("displacement", [face("start", *piece)], dy=0, dz=0),
                      cond("force", [face("side/q-e1", *piece)], fx=-1000 * math.cos(half), fy=0.0,
                           fz=1000 * math.sin(half))]
        for h in hs:
            label = f"r{int(radius)}-h{int(h)}"
            arc_steps += [{"op": "run", "label": label, "interface": contact("body6", "body3"), "study": study(order),
                           "h_mm": h, "surfaces": [cylinder([0, 0, 0], [0, 1, 0], radius)],
                           "expect": statics("~body3|body6", "body6", 0, "fixed")},
                          reference25(label, order, g25[fixture])]
    sphere_steps = [{"op": "start", "fixture": "sphere_seat"}, material("body3", "steel"), material("body6", "steel"),
                    cond("symmetry", seated("body3", ["start", "end"])), cond("symmetry", seated("body6", ["start", "end"])),
                    cond("fixed", seated("body3", ["side/e0"])), cond("pressure", seated("body6", ["side/q-e1"]), pa=1e7)]
    for order in (1, 2):
        label = f"sphere-o{order}"
        sphere_steps += [{"op": "run", "label": label, "interface": contact("body6", "body3"), "study": study(order),
                          "h_mm": 3.0, "surfaces": [sphere([0, 10, 0], 10)],
                          "expect": statics("~body3|body6", "body6", 1, "fixed")},
                         reference25(label, order, g25["sphere_seat"], true_normal=True)]
    cases.append({
        "id": "CT25", "criteria": [2, 4], "status": "wired",
        "title": "Shallow curved contacts under a pressure that varies along them: two arcs and a spherical cap",
        "start": "arc_r50", "steps": arc_steps + sphere_steps, "expect_text": g25["text"]})

    # CT26: curved elements at order 2
    g26 = MEASURED25["curved"]
    pin_steps = [material("body3", "steel"), material("body6", "steel"), cond("symmetry", cup), cond("symmetry", pin),
                 cond("fixed", seated("body3", ["side/e0"])), cond("pressure", seated("body6", ["side/q-e2"]), pa=1e7)]
    runs26 = []
    for shape in ("straight", "curved"):
        runs26.append({"op": "run", "label": f"pin-{shape}", "interface": contact("body6", "body3"),
                       "study": study(2, **({"element_shape": "curved"} if shape == "curved" else {})), "h_mm": 2.5,
                       "surfaces": [cylinder([0, 0, 0], [0, 1, 0], 10)],
                       "expect": {**statics("~body3|body6", "body6", 1, "fixed"),
                                  **({"normal_force_vs": {"run": "pin-straight", "tol": {"rel": g26["pin_tol"]}}}
                                     if shape == "curved" else {})}})
    seat26 = [{"op": "start", "fixture": "sphere_seat"}] + sphere_steps[1:7]
    for slave, master in (("body6", "body3"), ("body3", "body6")):
        for shape in ("straight", "curved"):
            label = f"sphere-{slave}-{shape}"
            seat26.append({"op": "run", "label": label, "interface": contact(slave, master),
                           "study": study(2, **({"element_shape": "curved"} if shape == "curved" else {})),
                           "h_mm": 3.0, "surfaces": [sphere([0, 10, 0], 10)],
                           "expect": {**statics("~body3|body6", "body6", 1, "fixed"),
                                      **({"normal_force_vs": {"run": f"sphere-{slave}-straight",
                                                              "tol": {"rel": g26["sphere_tol"]}}}
                                         if shape == "curved" else {})}})
    cases.append({
        "id": "CT26", "criteria": [2, 7], "status": "wired",
        "title": "Curved elements at order 2: a pin in a blind hole and a spherical seat, either body the slave",
        "start": "pin_in_hole", "steps": pin_steps + runs26 + seat26, "expect_text": g26["text"]})

    # CT27: a pair with one body left out of the study
    three = [material("body3", "steel"), material("body8", "steel"), material("body12", "steel"),
             cond("fixed", [face("start")]), cond("pressure", ["body8/extrude6/sketch5/side/b-right"], pa=1e6)]
    runs27 = [{"op": "run", "label": name, "interface": state("body8", "body12", name),
               "study": study(1, bodies=["body3", "body8"]), "h_mm": 2.5,
               "expect": {"pairs_absent": ["body8", "body12"], "studio_reads": "isCadStructuralRecord"}}
              for name in ("contact", "separated")]
    cases.append({
        "id": "CT27", "criteria": [6], "status": "wired",
        "title": "A pair with one of its bodies left out of the study: the run, overlaps and Studio's reading",
        "start": "three_blocks", "steps": three + runs27,
        "expect_text": (
            "Three steel blocks 10 x 10 x 5 mm stacked (body3, body8, body12), body3's bottom held, 1 MPa on a side of "
            "body8; a structural study of body3 and body8 only (bodies), the top block left out, at order 1 and "
            "h 2.5 mm, with the pair body8 | body12 set once in contact and once separated. The study leaves body12 out, "
            "so its pair with body8 is not solved: each run solves (a record, not a refusal), the record's "
            "values.overlaps and values.contacts have no entry for the pair, and Studio's reader of a structural record "
            "(isCadStructuralRecord in workspace-cad-heat-record.mjs, run by Node) accepts the record.")})


    # CT28: a contact in a study none of whose bodies is supported (the coordinator, 2027-01-01)
    loose = [material("body3", "steel"), material("body8", "steel"), material("body12", "steel"),
             cond("fixed", [face("start")]), cond("pressure", ["body12/extrude10/sketch9/end"], pa=1e6)]
    refusals28 = []
    for order in (1, 2):
        for name, reason in (("contact", "none"), ("separated", "none"), ("bonded", "none")):
            entry = {"op": "refused", "label": f"o{order}-{name}", "interface": state("body8", "body12", name),
                     "study": study(order, bodies=["body8", "body12"]), "h_mm": 2.5, "code": "CAD_STRUCTURE_ANCHOR",
                     "when": "before_solve", "params_reason": reason}
            if name == "contact":
                entry.update({"params_bodies": ["body8", "body12"]})
            refusals28.append(entry)
    cases.append({
        "id": "CT28", "criteria": [5, 8], "status": "wired",
        "title": "A contact in a study none of whose bodies is supported: refused as unsupported, not a failed worker",
        "start": "one_wall", "steps": loose + refusals28,
        "expect_text": (
            "CT17's floor (body3) with one wall (body8) and the block beside it (body12); the floor's bottom held and "
            "1 MPa on the block's top, but the structural study solves only the wall and the block (bodies), so the "
            "floor and its support are left out and nothing the study solves is supported; the wall and the block in "
            "contact, order 1 and 2 at h 2.5 mm. Section 11.6 (decided 2027-01-01): groups joined through contact "
            "pairs with no support on any of them are refused before the mesh as a group with no support is "
            "(version 11 section 9): CAD_STRUCTURE_ANCHOR, reason none, bodies every body of them (here body8 and "
            "body12, compared as a set). The same study with the pair separated, and with it bonded (no entry), is "
            "refused the same way, reason none. Registered first with contact_free and nine free motions, before "
            "section 11.6 took this decision.")})

    # CT29: two listed bodies in contact joined through a left-out body at a shared edge (the coordinator, 2027-01-02)
    wall, block = "body8/extrude6/sketch5", "body12/extrude10/sketch9"
    held29 = [material("body3", "steel"), material("body8", "steel"), material("body12", "steel"),
              cond("fixed", [face("start")]), cond("fixed", [f"{wall}/side/b-left"]),
              cond("fixed", [f"{block}/side/c-right"]), cond("pressure", [f"{block}/end"], pa=1e6)]
    runs29 = [{"op": "run", "label": f"o{order}", "interface": state("body8", "body12", "contact"),
               "study": study(order, bodies=["body8", "body12"]), "h_mm": 2.5,
               "expect": {"reaction_balances_load": {"support": "fixed", "axis": 2, "tol": {"rel": PATCH}}}}
              for order in (1, 2)]
    cases.append({
        "id": "CT29", "criteria": [5, 8], "status": "wired",
        "title": "A contact of two listed bodies that a left-out body meets at their shared edge: it solves",
        "start": "one_wall", "steps": held29 + runs29,
        "expect_text": (
            "CT17's floor (body3) with one wall (body8) and the block beside it (body12), all steel; the floor's "
            "bottom held, the wall and the block each held on their own (the wall's outer face at x = 0 and the "
            "block's outer face at x = 25 mm fixed), 1 MPa on the block's top; the structural study solves only the "
            "wall and the block (bodies), in contact (the wall the slave), order 1 and 2 at h 2.5 mm. The floor is "
            "left out; both listed bodies meet it along the edge they share at x = 5 mm, z = 5 mm. The listed mesh "
            "parts the nodes that only the left-out floor joined (version 16 section 18.2 as the listed re-split "
            "writes it), so the pair is two bodies and solves, with every_contact_run's checks. Statics, within "
            "1e-9: the supports are the only other forces, so the fixed faces' reactions along z sum to the total "
            "load. Each body is held on its own, so the contact's force is not decided by statics and is not gated. "
            "Registered first as refused after meshing with CAD_STRUCTURE, reason contact_shared_edge, params "
            "{reason, pair ~body8|body12, bodies [body8, body12], left_out [body3], joined [[body8, body12]]}, the "
            "server's answer before the re-split.")})

    # CT30 to CT33: the third review (the coordinator, 2027-01-02), registered before the fix: runs it refuses that
    # should solve, and a refusal it misses
    def ex(body, name):
        return f"body3/extrude2/sketch1/{name}" if body == "body3" else f"body6/extrude5/sketch4/{name}"

    def rv(body, name):
        return f"body3/revolve2/sketch1/{name}" if body == "body3" else f"body6/revolve5/sketch4/{name}"

    def statics30(tag, body, axis, factor=None):
        out = {"contact_force_balances_load": {"tag": tag, "body": body, "axis": axis, "tol": {"rel": PATCH}}}
        if factor is not None:
            out["normal_force_balances_load"] = {"tag": tag, "body": body, "axis": axis, "factor": factor,
                                                 "tol": {"rel": PATCH}}
        return out

    steel2 = [material("body3", "steel"), material("body6", "steel")]
    steps30 = []
    for angle in (20, 45):
        c30 = math.cos(math.radians(angle))
        steps30 += [{"op": "start", "fixture": f"tilted_{angle}"}, *steel2,
                    cond("fixed", [ex("body3", "side/e0")]),
                    cond("symmetry", [ex("body3", f) for f in ("side/e1", "side/e3", "start", "end")]
                         + [ex("body6", f) for f in ("side/q-e1", "side/q-e3", "start", "end")]),
                    cond("pressure", [ex("body6", "side/q-e2")], pa=1e6)]
        steps30 += [{"op": "run", "label": f"tilt{angle}-o{order}", "interface": contact("body6", "body3"),
                     "study": study(order), "h_mm": 2.5,
                     "expect": {"contacts": {"~body3|body6": {"normal_force_n": {"value": 50.0 / c30,
                                                                                 "tol": {"rel": PATCH}}}},
                                **statics30("~body3|body6", "body6", 1, c30),
                                "reaction_balances_load": {"support": "fixed", "axis": 1, "tol": {"rel": PATCH}}}}
                    for order in (1, 2)]
    c20 = math.cos(math.radians(20))
    steps30 += [{"op": "start", "fixture": "vee_20"}, *steel2, cond("fixed", [ex("body3", "side/e0")]),
                cond("symmetry", [ex(b, f) for b in ("body3", "body6") for f in ("start", "end")]),
                cond("pressure", [ex("body6", "side/q-e3")], pa=1e6)]
    steps30 += [{"op": "run", "label": f"vee-o{order}", "interface": contact("body6", "body3"), "study": study(order),
                 "h_mm": 2.5, "expect": {"contacts": {"~body3|body6": {"normal_force_n": {"value": 100.0 / c20,
                                                                                          "tol": {"rel": PATCH}}}},
                                         **statics30("~body3|body6", "body6", 1, c20)}} for order in (1, 2)]
    cases.append({
        "id": "CT30a", "criteria": [2, 4], "status": "wired",
        "title": "Two blocks meeting on a plane tilted by 20 and 45 degrees, and a wedge in a V-groove: N = P / cos",
        "start": "tilted_20", "steps": steps30,
        "expect_text": (
            "Two steel blocks 10 mm wide (x) and 5 mm deep (z) meeting on a plane tilted about z by 20 and then 45 "
            "degrees (body3 below y = 5 mm + x tan(angle), body6 above it to 5 mm over its highest point); body3's "
            "bottom held, both blocks' sides at x = 0 and 10 mm and their faces at z = 0 and 5 mm held by symmetry, "
            "1 MPa on body6's top (50 N), body6 the slave; order 1 and 2 at h 2.5 mm. The symmetry supports take no "
            "force along y, so the contact carries the load along y: P = 50 N, and on a plane the force is N times the "
            "normal, so N cos(angle) = P: normal_force_n 53.2089 N at 20 degrees and 70.7107 N at 45 degrees, within "
            "1e-9, with the contact's force on body6 along y equal to its load and the held bottom's reaction equal to "
            "the total load (1e-9). And a wedge (body6) in a V-groove (body3), both faces at 20 degrees and 10 mm wide "
            "each, 5 mm deep, held only by the groove, symmetry at z = 0 and 5 mm and body3's bottom: 1 MPa on the "
            "wedge's 20 x 5 mm top (100 N); nothing but the contact takes force along x or y, so both faces press "
            "alike and normal_force_n is 100 / cos 20 = 106.4178 N (1e-9), order 1 and 2 at h 2.5 mm.")})

    vee_steps = [{"op": "add_instance", "instance": "inst1", "part": "partdef1",
                  "placement": {"translation": [0, 0, 0], "rotation": {"axis": [0, 0, 1], "angle": 30}}},
                 {"op": "add_constraint", "constraint": {"id": "ac5", "kind": "fixed", "instance": "inst1"}},
                 {"op": "set_body", "body": "partdef1:body3", "thermal_conductivity": 10.0, **MATERIALS["steel"]},
                 {"op": "set_body", "body": "partdef1:body6", "thermal_conductivity": 10.0, **MATERIALS["steel"]},
                 cond("fixed", ["inst1:" + ex("body3", "side/e0")]),
                 cond("symmetry", ["inst1:" + ex(b, f) for b in ("body3", "body6") for f in ("start", "end")]),
                 cond("pressure", ["inst1:" + ex("body6", "side/q-e3")], pa=1e6),
                 {"op": "set_interface", "bodies": ["inst1:body6", "inst1:body3"], "state": "contact"}]
    vee_steps += [{"op": "run", "label": f"o{order}", "study": study(order), "h_mm": 2.5,
                   "expect": {"contacts": {"~inst1:body3|inst1:body6": {
                       "normal_force_n": {"value": 100.0 / c20, "tol": {"rel": PATCH}}}}}} for order in (1, 2)]
    cases.append({
        "id": "CT30b", "criteria": [1, 2], "status": "wired",
        "title": "CT30a's wedge in its V-groove as one instance of an assembly turned 30 degrees: the same force",
        "parts": {"partdef1": "vee_20_part"}, "steps": vee_steps,
        "expect_text": (
            "CT30a's wedge and V-groove as the part of an assembly, placed once (inst1) turned 30 degrees about z: the "
            "groove's bottom, the wedge's top and both faces tilted in the model, the faces at z = 0 and 5 mm still "
            "normal to z and held by symmetry (a symmetry face must be normal to an axis, version 11, which is why the "
            "wedge and not CT30a's tilted blocks, held on their sides, is turned). The turn moves nothing the statics "
            "decides: normal_force_n 100 / cos 20 = 106.4178 N as the unturned wedge in CT30a, within 1e-9, order 1 "
            "and 2 at h 2.5 mm, with the tag of the qualified IDs.")})

    alpha = math.atan(3.0 / 10.0)
    sym31 = cond("symmetry", [rv(b, f) for b in ("body3", "body6") for f in ("start", "end")])
    steps31 = []
    for fixture, top, h, surfaces, factor in (
            ("shallow_pin", "side/q-e2", 5.0, [cylinder([0, 0, 0], [0, 1, 0], 20)], None),
            ("full_cone", "side/q-e1", 1.5, [cone([0, 0, 0], [0, 1, 0], math.degrees(alpha))], math.sin(alpha)),
            ("filleted_pin", "side/q-e3", 2.5, [cylinder([0, 0, 0], [0, 1, 0], 10),
                                                torus([0, 5.2, 0], [0, 1, 0], 9.8, 0.2)], None)):
        steps31 += [{"op": "start", "fixture": fixture}, *steel2, sym31, cond("fixed", [rv("body3", "side/e0")]),
                    cond("pressure", [rv("body6", top)], pa=1e7)]
        steps31 += [{"op": "run", "label": f"{fixture}-o{order}", "interface": contact("body6", "body3"),
                     "study": study(order), "h_mm": h, "surfaces": surfaces,
                     "expect": {**statics30("~body3|body6", "body6", 1, factor),
                                "reaction_balances_load": {"support": "fixed", "axis": 1, "tol": {"rel": PATCH}}}}
                    for order in (1, 2)]
    cases.append({
        "id": "CT31", "criteria": [2, 4], "status": "wired",
        "title": "Narrow strips and a tip: a pin in a 2 mm deep hole, a whole cone, a pin with a 0.2 mm fillet",
        "start": "shallow_pin", "steps": steps31,
        "expect_text": (
            "Quarters (revolved 90 degrees about y, both cut planes of each body held by symmetry, the lower body's "
            "bottom held, 10 MPa on the upper body's top, the upper body the slave), order 1 and 2. A pin of radius 20 "
            "mm in a blind hole 2 mm deep (body3: r 0 to 25, y 0 to 7 mm; body6: r 0 to 20, y 5 to 10 mm) at h 5 mm: "
            "the wall a strip narrower than an element. A whole cone, radius 3 mm and 10 mm high, its tip down in a "
            "conical seat (body3: r 0 to 6, y -2 to 10 mm; body6 the cone, tip at the origin) at h 1.5 mm: the contact "
            "runs to the tip, on the axis. A pin of radius 10 mm in a blind hole 10 mm deep whose bottom corner and "
            "the pin's are rounded by 0.2 mm, so the two coincide on a torus strip (body3: r 0 to 15, y 0 to 15 mm; "
            "body6: r 0 to 10, y 5 to 20 mm) at h 2.5 mm. Each must solve. Statics, within 1e-9: the symmetry planes "
            "take no force along y, so the contact's force on the upper body along y equals its load and the held "
            "bottom's reaction the total load; on the cone the true normal's component along y is sin(alpha) "
            "everywhere (alpha = atan(3/10) = 16.699 degrees, the half angle), so normal_force_n sin(alpha) equals the "
            "load, N = P / sin(alpha). Each run lists its surfaces (the torus too), so every_contact_run checks the "
            "force with the true normal.")})

    # CT31b: whole revolutions, a tip and a drill point (the coordinator, 2027-01-02), registered before the fix
    steps31b = []
    for fixture, side, top, h, half in (("whole_cone", "side/q-e1", "side/q-e2", 1.5, math.degrees(alpha)),
                                        ("drill_point_pin", "side/q-e1", "side/q-e2", 2.5, 59.0)):
        steps31b += [{"op": "start", "fixture": fixture}, *steel2, cond("fixed", [rv("body3", "side/e0")]),
                     cond("displacement", [rv("body6", side)], dx=0.0, dz=0.0),
                     cond("pressure", [rv("body6", top)], pa=1e7)]
        steps31b += [{"op": "run", "label": f"{fixture}-o{order}", "interface": contact("body6", "body3"),
                      "study": study(order), "h_mm": h,
                      "surfaces": [cone([0, 0, 0], [0, 1, 0], half), cylinder([0, 0, 0], [0, 1, 0],
                                                                              3.0 if fixture == "whole_cone" else 5.0)],
                      "expect": {**statics30("~body3|body6", "body6", 1, math.sin(math.radians(half))),
                                 "reaction_balances_load": {"support": "fixed", "axis": 1, "tol": {"rel": PATCH}}}}
                     for order in (1, 2)]
    cases.append({
        "id": "CT31b", "criteria": [2, 4], "status": "wired",
        "title": "A whole cone and a pin in a drill-point hole, revolved through 360 degrees: N = P / sin",
        "start": "whole_cone", "steps": steps31b,
        "expect_text": (
            "Whole revolutions (360 degrees about y, no cut plane, no symmetry), order 1 and 2, the lower body's "
            "bottom held, 10 MPa on the upper body's top, the upper body the slave. A cone of radius 3 mm and 10 mm "
            "high, tip down in a conical seat as CT31's (body3: r 0 to 6, y -2 to 10 mm), with a collar of radius 3 "
            "mm from y = 10 to 12 mm above the seat (body6) at h 1.5 mm; and a pin of radius 5 mm whose end is a "
            "drill point of half angle 59 degrees, in the matching conical hole of a block (body3: r 0 to 12 mm, y -3 "
            "mm to the rim at 5 / tan 59 = 3.004 mm), standing 10 mm above the rim, at h 2.5 mm: each touches only on "
            "the cone, to its tip. Nothing but the contact would hold the upper body about the axis, a motion the "
            "contact leaves free (contact_free), so the upper body's side above the lower one (the collar, the pin's "
            "side) is held by dx = dz = 0: that stops the turn about y, and the lateral motion the contact already "
            "holds, and takes no force along y. Each must solve. Statics, within 1e-9: the contact's force on the "
            "upper body along y equals its load and the held bottom's reaction the total load; the true normal's "
            "component along y is sin of the half angle on the whole cone, so normal_force_n sin(half angle) equals "
            "the load, N = P / sin: alpha = atan(3/10) = 16.699 degrees for the cone, 59 degrees for the drill point. "
            "Each run lists its cone and cylinder, so every_contact_run checks the force with the true normal.")})

    steps32 = []
    for fixture, h in (("quarter_column", 5.0), ("quarter_washer", 2.0)):
        steps32 += [{"op": "start", "fixture": fixture}, *steel2, cond("fixed", [ex("body3", "end")]),
                    cond("symmetry", [ex("body3", "side/e0"), ex("body3", "side/e3"), ex("body6", "side/q-e0"),
                                      ex("body6", "side/q-e2")]),
                    cond("pressure", [ex("body6", "end")], pa=1e6)]
        steps32 += [{"op": "run", "label": f"{fixture}-{shape}", "interface": contact("body6", "body3"),
                     "study": study(2, **({"element_shape": "curved"} if shape == "curved" else {})), "h_mm": h,
                     "expect": {**statics30("~body3|body6", "body6", 2, 1.0),
                                "reaction_balances_load": {"support": "fixed", "axis": 2, "tol": {"rel": PATCH}}}}
                    for shape in ("straight", "curved")]
    cases.append({
        "id": "CT32", "criteria": [2, 7], "status": "wired",
        "title": "A flat contact with a round edge at order 2, straight and curved: a quarter column and washer",
        "start": "quarter_column", "steps": steps32,
        "expect_text": (
            "A steel plate (body3, z -5 to 0 mm) with, standing on its top, a quarter of a column of radius 10 mm "
            "(body6, 10 mm high) at h 5 mm, and then a quarter of a washer, radii 3 and 10 mm, 2 mm thick, at h 2 mm; "
            "the planes x = 0 and y = 0 of both bodies held by symmetry, the plate's bottom held, 1 MPa on the upper "
            "body's top, the upper body the slave; order 2 with element_shape curved and without it (straight). A "
            "quarter washer, not a half: a half held by one symmetry plane would be free along x and about z "
            "(contact_free). The contact is flat, its edge round. Each must solve. Statics, within 1e-9: the "
            "symmetry planes take no force along z, so the contact's force on the upper body along z equals its load, "
            "the normal force equals it too (the normal is z everywhere), and the held bottom's reaction is the total "
            "load.")})

    bridge = [*[material(b, "steel") for b in ("body3", "body8", "body12", "body16")], cond("fixed", [face("start")])]
    apart33 = [state("body8", "body3", "contact"), state("body12", "body3", "bonded"),
               state("body8", "body12", "separated")]
    free33 = {"reason": "contact_free", "bodies": ["body8"],
              "free": [moves((["body8"], shift("x"))), moves((["body8"], shift("y"))),
                       moves((["body8"], turn("z", [5.0, 5.0, 7.5])))]}
    refusals33 = [{"op": "refused", "label": f"o{order}", "interfaces": apart33,
                   "study": study(order, bodies=["body3", "body8", "body12"]), "h_mm": 2.5,
                   "code": "CAD_STRUCTURE_ANCHOR", "when": "before_solve", "params": free33,
                   "params_tol": {f"free/2/moves/0/motion/point_mm/{k}": {"abs": 1e-6} for k in range(3)}}
                  for order in (1, 2)]
    cases.append({
        "id": "CT33", "criteria": [5, 8], "status": "wired",
        "title": "A contact whose two bodies a left-out body joined across a third: P is free on its frictionless face",
        "start": "bridged_blocks",
        "steps": [*bridge, cond("pressure", ["body8/extrude6/sketch5/side/b-left"], pa=1e6), *refusals33],
        "expect_text": (
            "A steel plate S (body3, 20 x 10 x 5 mm), two blocks on it side by side, P (body8, x 0 to 10 mm) and Q "
            "(body12, x 10 to 20 mm), 10 x 10 x 5 mm each, and a bridge E (body16, x 5 to 15 mm, 3 mm high) on top "
            "across both; S's bottom held, 1 MPa on P's side at x = 0. P and S in contact (P the slave), Q and S "
            "bonded, P and Q separated, E bonded to both; the structural study solves S, P and Q (bodies), leaving "
            "E out. The listed mesh parts the nodes that only E joined (version 16 section 18.2 as the listed "
            "re-split writes it), so P is its own body, and nothing holds it but its frictionless contact with S: "
            "refused before the solve as section 11.6 refuses a body the contacts leave free, CAD_STRUCTURE_ANCHOR, "
            "params exactly {reason contact_free, bodies [body8], free: P's translation along x, along y, and its "
            "rotation about z through (5, 5, 7.5) mm (its centroid; the point within 1e-6 mm)}, at order 1 and 2. "
            "The geometry decides it: P stands on a plane and is pushed along it. Registered first as refused after "
            "meshing with CAD_STRUCTURE, reason contact_shared_edge, params {reason, pair ~body3|body8, bodies "
            "[body8, body3], left_out [body16], joined [[body8, body12]]}, the server's answer before the re-split, "
            "when E still tied P to Q and so to S.")})

    # CT33b: CT33's layout with P held on its sides, so that the pair the bridge once tied must solve (the coordinator,
    # 2027-01-02)
    p33 = "body8/extrude6/sketch5"
    runs33b = [{"op": "run", "label": f"o{order}", "interfaces": apart33,
                "study": study(order, bodies=["body3", "body8", "body12"]), "h_mm": 2.5,
                "expect": {"contact_force_balances_load": {"tag": "~body3|body8", "body": "body8", "axis": 2,
                                                           "tol": {"rel": PATCH}},
                           "normal_force_balances_load": {"tag": "~body3|body8", "body": "body8", "axis": 2,
                                                          "factor": 1.0, "tol": {"rel": PATCH}},
                           "reaction_balances_load": {"support": "fixed", "axis": 2, "tol": {"rel": PATCH}}}}
               for order in (1, 2)]
    cases.append({
        "id": "CT33b", "criteria": [2, 5], "status": "wired",
        "title": "CT33's blocks with P held on its sides: the contact the bridge once tied solves, its force the load",
        "start": "bridged_blocks",
        "steps": [*bridge, cond("symmetry", [f"{p33}/side/b-left", f"{p33}/side/b-bottom"]),
                  cond("pressure", [f"{p33}/end"], pa=1e6), *runs33b],
        "expect_text": (
            "CT33's plate S, blocks P and Q and bridge E, with the same interfaces (P and S in contact, P the slave; "
            "Q and S bonded; P and Q separated; E bonded to both and left out of the study of S, P and Q), S's bottom "
            "held; now P's faces at x = 0 and y = 0 held by symmetry, which stop it sliding along x and y and turning "
            "about z but take no force along z, and 1 MPa on P's top (100 N; E, left out, covers part of it, and the "
            "load acts on all of it). Order 1 and 2 at h 2.5 mm. It must solve: the listed mesh parts the nodes only "
            "E joined, so P and S are two bodies and the contact between them is solved. Statics, within 1e-9: "
            "nothing but the contact holds P along z, so the contact's force on P along z equals P's load; the "
            "contact is flat with its normal along z, so normal_force_n equals it too; and S's held bottom reacts "
            "the total load.")})

    # CT34 to CT36: the fourth review (the coordinator, 2027-01-02), registered before the fix
    sym_rv = cond("symmetry", [rv(b, f) for b in ("body3", "body6") for f in ("start", "end")])
    steps34 = []
    for fixture, fillet, tolerance in (("fillet_pin_r3", 3.0, 3.0), ("fillet_pin_r1", 1.0, 2.0)):
        surfaces = [cylinder([0, 0, 0], [0, 1, 0], 10), torus([0, 5 + fillet, 0], [0, 1, 0], 10 - fillet, fillet)]
        steps34 += [{"op": "start", "fixture": fixture}, *steel2, sym_rv, cond("fixed", [rv("body3", "side/e0")]),
                    cond("pressure", [rv("body6", "side/q-e3")], pa=1e7),
                    {"op": "run", "label": fixture, "interface": contact("body6", "body3"),
                     "study": study(2, element_shape="curved", mesh={"curve_tolerance_mm": tolerance}), "h_mm": 8.0,
                     "surfaces": surfaces,
                     "expect": {**statics30("~body3|body6", "body6", 1),
                                "reaction_balances_load": {"support": "fixed", "axis": 1, "tol": {"rel": PATCH}}}},
                    {"op": "same_mesh_contact_reference", "label": fixture, "reference": "cad_contact_reference.solve",
                     "contact_normal": "surfaces", "curved": True,
                     "expect": {"lateral_force_n": {"axis": 1, "tol": {"rel": M34["lateral_tol"]}},
                                "if_mesh_not_whole": "not_compared"}}]
    cases.append({
        "id": "CT34", "criteria": [2, 7], "status": "wired",
        "title": "A pin seated with a rounded edge at order 2, curved, a coarse mesh: the side force of the true torus",
        "start": "fillet_pin_r3", "steps": steps34, "expect_text": M34["text"]})

    steps35 = [{"op": "start", "fixture": "small_fillet_pin"}, *steel2, sym_rv, cond("fixed", [rv("body3", "side/e0")]),
               cond("pressure", [rv("body6", "side/q-e3")], pa=1e7)]
    steps35 += [{"op": "run", "label": f"o{order}", "interface": contact("body6", "body3"), "study": study(order),
                 "h_mm": 2.0,
                 "surfaces": [cylinder([0, 0, 0], [0, 1, 0], 3), torus([0, 2.04, 0], [0, 1, 0], 2.96, 0.04)],
                 "expect": {**statics30("~body3|body6", "body6", 1),
                            "reaction_balances_load": {"support": "fixed", "axis": 1, "tol": {"rel": PATCH}}}}
                for order in (1, 2)]
    cases.append({
        "id": "CT35", "criteria": [2, 4], "status": "wired",
        "title": "A pin of radius 3 mm with a 0.04 mm fillet at h 2 mm: a fillet far under the mesh size still solves",
        "start": "small_fillet_pin", "steps": steps35, "expect_text": (
            "CT31's filleted pin made small: a pin of radius 3 mm in a blind hole 4 mm deep (body3: r 0 to 6 mm, y 0 "
            "to 6 mm; body6: r 0 to 3 mm, y 2 to 8 mm), the hole's bottom corner and the pin's rounded by 0.04 mm, a "
            "quarter (both cut planes of each body held by symmetry), the hole's block held at its bottom, 10 MPa on "
            "the pin's top, the pin the slave; order 1 and 2 at h 2 mm, the fillet 50 times smaller than the mesh "
            "size. It must solve (not be refused). Statics, within 1e-9: the symmetry planes take no force along y, "
            "so the contact's force on the pin along y equals its load and the held bottom's reaction the total load. "
            "Each run lists its cylinder and torus, so every_contact_run checks the force with the true normal.")})

    half36 = math.atan(0.5 / 3.0)
    steps36 = [{"op": "start", "fixture": "slender_cone"}, *steel2, cond("fixed", [rv("body3", "side/e0")]),
               cond("displacement", [rv("body6", "side/q-e1")], dx=0.0, dz=0.0),
               cond("pressure", [rv("body6", "side/q-e2")], pa=1e7)]
    steps36 += [{"op": "run", "label": f"o{order}", "interface": contact("body6", "body3"), "study": study(order),
                 "h_mm": 1.0, "surfaces": [cone([0, 0, 0], [0, 1, 0], math.degrees(half36)),
                                           cylinder([0, 0, 0], [0, 1, 0], 0.5)],
                 "expect": {**statics30("~body3|body6", "body6", 1, math.sin(half36)),
                            "reaction_balances_load": {"support": "fixed", "axis": 1, "tol": {"rel": PATCH}}}}
                for order in (1, 2)]
    cases.append({
        "id": "CT36", "criteria": [2, 4], "status": "wired",
        "title": "A slender whole cone, radius 0.5 mm and 3 mm long, at h 1 mm: N = P / sin",
        "start": "slender_cone", "steps": steps36, "expect_text": (
            "CT31b's whole cone made slender: a cone of radius 0.5 mm and 3 mm long, tip down in a conical seat "
            "(body3: r 0 to 1.5 mm, y -1 to 3 mm), with a collar of radius 0.5 mm from y = 3 to 3.5 mm above the seat "
            "(body6), revolved through 360 degrees; the seat's bottom held, the collar's side held by dx = dz = 0 (it "
            "stops the turn about y, which the contact leaves free, and takes no force along y), 10 MPa on the "
            "collar's top, the cone the slave; order 1 and 2 at h 1 mm, the cone's radius half the mesh size. It must "
            "solve. Statics, within 1e-9: the contact's force on the cone along y equals its load and the held "
            "bottom's reaction the total load; the true normal's component along y is sin(alpha) on the whole cone "
            "(alpha = atan(0.5 / 3) = 9.462 degrees), so normal_force_n sin(alpha) equals the load, N = P / "
            "sin(alpha). Each run lists its cone and cylinder.")})

    # CT37: needle triangles at a whole cone's tip (the fifth review, the coordinator, 2027-01-02), registered before
    # the fix: a known load of 1.8 N on the collar's top, N sin(alpha) = P
    steps37 = []
    for fixture, radius, height in (("needle_cone", 0.3, 2.0), ("slender_cone_wide", 0.5, 3.0)):
        half = math.atan(radius / height)
        steps37 += [{"op": "start", "fixture": fixture}, *steel2, cond("fixed", [rv("body3", "side/e0")]),
                    cond("displacement", [rv("body6", "side/q-e1")], dx=0.0, dz=0.0),
                    cond("force", [rv("body6", "side/q-e2")], fx=0, fy=-1.8, fz=0)]
        steps37 += [{"op": "run", "label": f"{fixture}-o{order}", "interface": contact("body6", "body3"),
                     "study": study(order), "h_mm": 1.0,
                     "surfaces": [cone([0, 0, 0], [0, 1, 0], math.degrees(half)),
                                  cylinder([0, 0, 0], [0, 1, 0], radius)],
                     "expect": {"contacts": {"~body3|body6": {"normal_force_n": {"value": 1.8 / math.sin(half),
                                                                                 "tol": {"rel": PATCH}}}},
                                **statics30("~body3|body6", "body6", 1, math.sin(half)),
                                "reaction_balances_load": {"support": "fixed", "axis": 1, "tol": {"rel": PATCH}}}}
                    for order in (1, 2)]
    cases.append({
        "id": "CT37", "criteria": [2, 4], "status": "wired",
        "title": "Needle triangles at a whole cone's tip: N = P / sin with a known load of 1.8 N",
        "start": "needle_cone", "steps": steps37, "expect_text": (
            "Whole cones revolved through 360 degrees, tip down in a conical seat 4 mm wider than the cone (its outer "
            "radius the cone's radius plus 4 mm), the seat's bottom held, the collar's side held by dx = dz = 0, a "
            "force of 1.8 N down on the collar's top, the cone the slave; order 1 and 2 at h 1 mm with the default "
            "curve tolerance, so the triangles at the tip are needles. A cone of radius 0.3 mm and 2 mm long with a "
            "collar of radius 0.3 mm from y = 2 to 4 mm (body3: r 0 to 4.3 mm, y -1 to 2 mm), alpha = atan(0.3 / 2) "
            "= 8.531 degrees; and CT36's cone, radius 0.5 mm and 3 mm long with its collar from y = 3 to 3.5 mm, in "
            "a seat r 0 to 4.5 mm, y -1 to 3 mm, alpha = 9.462 degrees. It must solve. Statics, within 1e-9: the "
            "contact's force on the cone along y equals the load, the held bottom's reaction the total load, and "
            "normal_force_n is 1.8 N / sin(alpha) (12.135 N and 10.955 N), the true normal's component along y being "
            "sin(alpha) on the whole cone. Each run lists its cone and cylinder, so every_contact_run checks the "
            "force with the true normal.")})
    # CT38: a tube in a ring under pressure in its bore (the sixth review, the coordinator, 2027-01-02), registered
    # before the fix: against the axisymmetric solution of cad_tube_ring_reference.py
    steps38 = [{"op": "start", "fixture": "tube_ring"}, *steel2, cond("fixed", [rv("body3", "side/e0")]),
               cond("fixed", [rv("body6", "side/q-e0")]), cond("pressure", [rv("body6", "side/q-e3")], pa=1e6)]
    for order, h in ((1, 2.0), (1, 1.5), (1, 1.25), (1, 1.0), (2, 2.0)):
        label = f"o{order}-h{h:g}"
        steps38 += [{"op": "run", "label": label, "interface": contact("body6", "body3"), "study": study(order),
                     "h_mm": h, "surfaces": [cylinder([0, 0, 0], [0, 1, 0], 5.0)], "expect": {}},
                    {"op": "same_mesh_contact_reference", "label": label, "reference": "cad_contact_reference.solve",
                     "contact_normal": "surfaces", "nnls_fallback": True,
                     "expect": {"axisymmetric": {"force_n": M38["force_n"], "band_mm": [6.0, 9.0], "axis": 1,
                                                 "band_pressure_pa": M38["band_pressure_pa"], "floor": 0.01},
                                "if_mesh_not_whole": "not_compared"}}]
    cases.append({
        "id": "CT38", "criteria": [2, 7], "status": "registered",
        "title": "A tube in a ring under pressure in its bore: it settles, with the axisymmetric contact force",
        "start": "tube_ring", "steps": steps38, "expect_text": M38["text"]})

    return cases, lame, beams


def fixtures():
    return {
        "stack": stacked((10, 10, 5), (10, 10, 5)),
        "beams": stacked((100, 10, 5), (100, 10, 5)),
        "block_on_plate": stacked((30, 30, 5), (10, 10, 10)),
        "tee_e6": tee_on_plate((40, 20, 5), (20, 10, 10), (40, 10, 5), (4, 4, 2), 26.0),
        "tee_e12": tee_on_plate((40, 20, 5), (20, 10, 10), (40, 10, 5), (4, 4, 2), 32.0),
        "core_in_tube": core_in_tube(10, 20, 10),
        "block": part(box(10, 10, 5)),
        "three_stack": boxes((10, 10, 5), [("body8", face("end"), 0, 0, (10, 10, 5)),
                                           ("body12", "body8/extrude6/sketch5/end", 0, 0, (10, 10, 5)),
                                           ("body16", "body12/extrude10/sketch9/end", 0, 0, (10, 10, 5))]),
        "walls": walls(True),
        "one_wall": walls(False),
        "pin_in_hole": revolved([(0, 0), (15, 0), (15, 15), (10, 15), (10, 5), (0, 5)],
                                [(0, 5), (10, 5), (10, 15), (0, 15)]),
        "stepped_pin": revolved([(0, 0), (15, 0), (15, 20), (10, 20), (10, 12), (5, 12), (5, 5), (0, 5)],
                                [(0, 5), (5, 5), (5, 12), (10, 12), (10, 20), (0, 20)]),
        "two_pins": two_pins(),
        "small_cone": revolved([(0, 0), (6, 0), (6, 4), (4, 4), (0, 2)], [(0, 2), (4, 4), (0, 4)], angle=10),
        "gap_stack": gap_stack(),
        "cone_ring": cone_ring(9.0),
        "arc_r50": arc_pair(50.0, 10.0),
        "arc_r200": arc_pair(200.0, 20.0),
        "sphere_seat": sphere_seat(),
        "tilted_20": tilted_pair(20.0),
        "tilted_45": tilted_pair(45.0),
        "vee_20": vee_pair(20.0),
        "vee_20_part": part(vee_pair(20.0)),
        "shallow_pin": revolved([(0, 0), (25, 0), (25, 7), (20, 7), (20, 5), (0, 5)],
                                [(0, 5), (20, 5), (20, 10), (0, 10)]),
        "full_cone": revolved([(0, -2), (6, -2), (6, 10), (3, 10), (0, 0)], [(0, 0), (3, 10), (0, 10)]),
        "filleted_pin": filleted_pin(),
        "whole_cone": revolved([(0, -2), (6, -2), (6, 10), (3, 10), (0, 0)], [(0, 0), (3, 10), (3, 12), (0, 12)],
                               angle=360),
        "drill_point_pin": drill_point_pin(),
        "fillet_pin_r3": filleted_pin(3.0),
        "fillet_pin_r1": filleted_pin(1.0),
        "small_fillet_pin": filleted_pin(0.04, radius=3.0, floor=2.0, depth=4.0, above=2.0, outer=6.0),
        "slender_cone": revolved([(0, -1), (1.5, -1), (1.5, 3), (0.5, 3), (0, 0)], [(0, 0), (0.5, 3), (0.5, 3.5),
                                                                                     (0, 3.5)], angle=360),
        "needle_cone": revolved([(0, -1), (4.3, -1), (4.3, 2), (0.3, 2), (0, 0)], [(0, 0), (0.3, 2), (0.3, 4),
                                                                                  (0, 4)], angle=360),
        "slender_cone_wide": revolved([(0, -1), (4.5, -1), (4.5, 3), (0.5, 3), (0, 0)], [(0, 0), (0.5, 3),
                                                                                        (0.5, 3.5), (0, 3.5)],
                                      angle=360),
        "tube_ring": revolved([(5, 0), (8, 0), (8, 10), (5, 10)], [(3, 0), (5, 0), (5, 10), (3, 10)], angle=360),
        "quarter_column": quarter_column(),
        "quarter_washer": quarter_washer(),
        "bridged_blocks": bridged_blocks(),
        "three_blocks": boxes((10, 10, 5), [("body8", face("end"), 0, 0, (10, 10, 5)),
                                            ("body12", "body8/extrude6/sketch5/end", 0, 0, (10, 10, 5))]),
    }


def corpus():
    cases, _, _ = build()
    return {
        "format": "openphysics-cad-contact-cases",
        "version": 1,
        "registered": "2027-01-01",
        "registered_against": "contract version 17 section 11, draft (claude/cad17-contact-contract-2 00c4f3f793), "
                              "before any code of its solve",
        "page": "docs/packages/simcase/cad_contact_acceptance.md",
        "about": "Frictionless contact between CAD bodies (contract version 17 section 11): references from closed "
                 "forms, statics and an independent finite element code. Registered before implementation.",
        "units": "SI in materials, conditions other than dx, dy, dz and results unless a key says mm; geometry, "
                 "h_mm and dx, dy, dz in millimetres.",
        "materials": MATERIALS,
        "criteria": {
            "1": "A contact passes a uniform state exactly, at both orders, whichever body is the slave.",
            "2": "The record's contact values (force, area, pressing vertices, pressure, gap, overlap, work) are "
                 "consistent with the solve.",
            "3": "Sliding and curved contacts meet beam theory and Lame's compound cylinder within their 3D gap.",
            "4": "A partly lifting contact agrees with an independent code on the same mesh at the discretization's "
                 "tolerances.",
            "5": "Supports and contacts together hold a group, as section 11.6 says before and after the solve.",
            "6": "Nothing changes without a contact entry; the other study kinds treat a pair as section 11.4 says.",
            "7": "An assembly's instance bodies are paired as a part's bodies.",
            "8": "The refusals of sections 11.2 and 11.9 give their code, path and params.",
        },
        "steps": {
            "set_material": "A material for the body (version 11 section 4; thermal_conductivity 10 W/(m K) added "
                            "by the runner where the step gives none, as the modes corpus does).",
            "set_condition": "A structural condition on faces; a face named in words is found on the replayed model "
                             "by the runner as the words say.",
            "set_interface": "A pair's state (section 11.2); in a run step, interface is the entry the run uses "
                             "(None for none: bonded) and interfaces the entries when there are several.",
            "start": "Continue from a fixture, the conditions cleared.",
            "run": "Run the study at h_mm and check expect against the record.",
            "refused": "Run and expect the refusal's code and path or params (a motion written 'certificate' is "
                       "checked as the step's certificate says); a params value written as a phrase is "
                       "computed by the runner as it says, and one written 'not gated' is not compared. when: "
                       "before_solve (no factorization of the contact solve started), before_any_solve (nothing of "
                       "any study solved, a heat part included) or after_solve. params_tol: a tolerance for the "
                       "params value at that path; params otherwise compared exactly.",
            "compare_runs": "Compare a field of two runs on the same mesh.",
            "ratio": "The ratio of a quantity of two runs.",
            "same_mesh_contact_reference": "Solve the record's mesh again with cad_contact_reference.solve and compare.",
            "records_unchanged": "Run corpora before and after and compare their records.",
            "deferred": "(a key of a step) The step is not run, for the reason given, until the case is rewritten; "
                        "reported as not run, never as passed.",
            "without": "(a key of a run or refused step) Modules the solve cannot import meanwhile, as on a machine "
                       "without them; the runner puts a stub that raises ImportError first on the solve's import "
                       "path.",
            "time_limit_s": "(a key of a run or refused step) The study run's time limit set to this meanwhile (the "
                            "server's TIME_LIMIT_S); if_solved: what a run that solves within it is reported as.",
            "records_equal": "Run the study (also_studies beside it in the document) once with each of the two "
                             "interface entries and compare the two records as compare says; state_named: the "
                             "state the record names for the pair.",
            "sweep": "Run the sweep over the study as the run step would, and check each point as expect says.",
            "surfaces": "(a key of a run step) The closed forms of the curved faces the pair touches (cylinder: "
                        "point_mm, axis, radius_mm; cone: apex_mm, axis opening into the cone, half_angle_deg; sphere: "
                        "centre_mm, radius_mm): every_contact_run takes their true normal from them; \"normal\": "
                        "\"triangles\" marks a face that section 11.5 leaves to its triangles' normals (too few "
                        "points for its fit), whose true normal still bounds the check.",
            "params_reason": "(a key of a refused step) The params' reason, compared alone, where the other params "
                             "keys are not fixed by the contract.",
            "params_bodies": "(a key of a refused step) The params' bodies, as a set.",
            "free_count": "(a key of a refused step) The number of entries of the params' free.",
            "params_name": "(a key of a refused step) A string value of the params is the pair's tag (either order "
                           "of its bodies) and each body listed is a string value of the params.",
            "add_instance": "As the assembly corpus (cad_assembly_cases.json).",
            "add_constraint": "As the assembly corpus.",
            "set_body": "As the assembly corpus.",
        },
        "every_contact_run": {
            "about": "Checked by the runner on the record of every run that gives values.contacts, in every case "
                     "(added 2027-01-01 with CT19 to CT24, the coordinator's list; the server's own checks of section "
                     "11.8 had not caught a pair's force that disagrees with its pressure).",
            "balance": "The bodies joined by shared mesh nodes (bonded) or by a condition that spans them form a "
                       "group. For each group, the sum of loads_n and reactions_n of its conditions and of each "
                       "pair's force with one side in it (force_n on the slave, its opposite on the master) is at "
                       "most 1e-8 of the largest of those forces, and at least 1e-8 N (rounding).",
            "force_from_pressure": "force_n against -sum p n dA over the slave's contact triangles (the triangles "
                                   "the master has coincident), p from field.contacts linear between the vertices, "
                                   "n each triangle's outward normal: within 2 sin(delta / 2) of the pressure's "
                                   "integral, delta the largest angle between a triangle's normal and the true normal "
                                   "of its face (from the run's surfaces; 0 on a plane), plus 1 - cos(delta) for curved "
                                   "elements' area, and at least 1e-9 of the force. Where the run gives surfaces, "
                                   "force_n against -integral p n_true dA with the true normal at the points of a "
                                   "seven-point rule on each triangle, within 1 - cos(delta) of the pressure's "
                                   "integral (the mesh's second order).",
            "overlap": "The conditions hold at the vertices in their weighted form (section 11.5): no weighted gap "
                       "of field.contacts is below -1e-9 of the largest displacement; max_overlap_mm, the sides' "
                       "passing between the vertices, is not negative and is reported.",
        },
        "tolerances": {
            "rel": "|got - value| <= tol * |value|",
            "abs": "|got - value| <= tol",
            "abs_of_max": "|got - value| <= tol * the largest displacement magnitude of the run",
            "abs_of_norm": "|got - value| (vector) <= tol * |value|",
            "max_of_max_displacement": "got <= tol * the largest displacement magnitude of the run (mm)",
            "max_of_load_work": "|got| <= tol * load_work_j",
            "exact": "got == value",
        },
        "fixtures": fixtures(),
        "cases": cases,
    }


def main():
    text = json.dumps(corpus(), indent=1, ensure_ascii=False) + "\n"
    if "--check" in sys.argv:
        sys.exit(0 if OUT.read_text(encoding="utf-8") == text else 1)
    OUT.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
