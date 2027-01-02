# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two bodies in contact on faces of many shapes, each at a mesh size ``h`` and an element order, for the sweep of
test_studio_cad_contact_sweep.py (cad_document_v17.md section 11.8): every builder returns ``(document, load)``, the
document with one structural study ``study99`` and the pair ``~body3|body8`` in contact, and ``load`` the force in N
that the pair carries along its pressed direction (None where the statics give none to compare).

``order`` is 1, 2, or "curved" (order 2 with curved elements). Lengths in mm; one steel."""
import copy
import math

import cad_enclosure_docs as D

from simcase.studio import cad_heat, cad_replay

MATERIAL = dict(id="mat90", name="Steel", thermal_conductivity=50.0, density=7800.0, specific_heat=500.0,
                young_modulus=2e11, poisson_ratio=0.3, thermal_expansion=1.2e-5)
STUDY = "study99"


def _study(order):
    shape = dict(element_shape="curved") if order == "curved" else {}
    return dict(id=STUDY, name="S", kind="structural", element_order=1 if order == 1 else 2, **shape)


def _replayed(commands, workplanes=()):
    doc, refusal = cad_heat.upgrade_to_v6(D.doc(commands, list(workplanes)))
    assert refusal is None, refusal
    doc = dict(doc, version=17)
    got = cad_replay.replay(doc)
    assert got["ok"], got
    return doc, {b["id"]: b["face_table"] for b in got["bodies"]}


def _finder(table):
    def find(body, surface="plane", axis=None, value=None, where=None):
        return [f["reference"] for f in table[body] if f["surface"] == surface
                and (axis is None or abs(f["centroid_mm"][axis] - value) < 1e-6)
                and (where is None or where in f["reference"])]
    return find


def _with(doc, conditions, order):
    return dict(doc, next_id=200, materials=[MATERIAL],
                bodies=[dict(body="body3", material="mat90"), dict(body="body8", material="mat90")],
                interfaces=[{"bodies": ["body8", "body3"], "state": "contact"}],
                conditions=[dict(c, id=f"bc{80 + i}", unresolved=[]) for i, c in enumerate(conditions)],
                studies=[_study(order)])


def polygon(sid, corners, pre, plane="XY"):
    """A closed polygon sketch with its corners fixed by coordinates."""
    points = [{"id": f"{pre}{i}", "xy": [x + 0.001 * i, y - 0.001]} for i, (x, y) in enumerate(corners)]
    lines = [{"id": f"{pre}l{i}", "start": f"{pre}{i}", "end": f"{pre}{(i + 1) % len(corners)}"}
             for i in range(len(corners))]
    fixed = []
    for i, (x, y) in enumerate(corners):
        fixed += [{"id": f"{pre}x{i}", "kind": "coordinate", "point": f"{pre}{i}", "axis": "x", "value": x},
                  {"id": f"{pre}y{i}", "kind": "coordinate", "point": f"{pre}{i}", "axis": "y", "value": y}]
    return {"op": "sketch", "id": sid, "plane": plane, "points": points, "lines": lines, "arcs": [], "circles": [],
            "constraints": fixed}


def tilted_plane(order, theta=30.0):
    """Two blocks meeting on a plane tilted by ``theta`` degrees about z; 200 N down on the upper one, held along x
    and z: the contact carries the 200 N, its normal force 200 / cos(theta)."""
    t = math.tan(math.radians(theta))
    lo, hi = 10 - 10 * t, 10 + 10 * t
    doc, table = _replayed([polygon("s1", [(0, -30), (20, -30), (20, hi), (0, lo)], "a"), D.ext("e2", "s1", "body3", "new", 10),
                            polygon("s3", [(0, lo), (20, hi), (20, 50), (0, 50)], "b"), D.ext("e4", "s3", "body8", "new", 10)])
    find = _finder(table)
    conditions = [dict(kind="fixed", faces=find("body3", axis=1, value=-30)),
                  dict(kind="displacement", dx=0, dz=0, faces=find("body8", axis=0, value=0.0)),
                  dict(kind="pressure", pa=1e6, faces=find("body8", axis=1, value=50))]
    return _with(doc, conditions, order), 200.0


def rotated_instances(order, axis=(1.0, 2.0, 3.0), angle=37.0):
    """Two instances of one 20 x 10 x 5 plate stacked in contact in an assembly, both turned by ``angle`` degrees about
    ``axis``: the lower one fixed at its base, the upper one held on one side and pressed by 1 MPa on its top."""
    import json
    from pathlib import Path
    import numpy as np
    base = json.loads((Path(__file__).parent / "data" / "cad_assembly_pair.json").read_text(encoding="utf-8"))
    base = cad_replay.upgrade(base)["document"]
    a = np.asarray(axis) / np.linalg.norm(axis)
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    turn = c * np.eye(3) + s * np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]]) + (1 - c) * np.outer(a, a)
    rotation = {"axis": list(axis), "angle": angle}
    doc = copy.deepcopy(base)
    doc["instances"] = [{"id": "inst1", "part": "partdef1", "placement": {"rotation": rotation}},
                        {"id": "inst2", "part": "partdef1",
                         "placement": {"translation": [float(x) for x in turn @ [0, 0, 5]], "rotation": rotation}}]
    face = "body3/extrude2/sketch1"
    conditions = [dict(kind="fixed", faces=[f"inst1:{face}/start"]),
                  dict(kind="fixed", faces=[f"inst2:{face}/side/left"]),
                  dict(kind="pressure", pa=1e6, faces=[f"inst2:{face}/end"])]
    doc.update(next_id=200, materials=[MATERIAL], bodies=[dict(body="partdef1:body3", material="mat90")],
               interfaces=[{"bodies": ["inst1:body3", "inst2:body3"], "state": "contact"}],
               conditions=[dict(c, id=f"bc{80 + i}", unresolved=[]) for i, c in enumerate(conditions)],
               studies=[_study(order)])
    return doc, None


def pin(order, R=10.0, depth=10.0, fillet=0.0, quarter=True):
    """A pin of radius R in a blind hole of the same depth, quarter by symmetry (or whole, in the middle of its
    block), the hole's floor at depth; with ``fillet`` the pin's lower edge and the hole's floor edge rounded alike.
    10 MPa on the quarter pin's top, which the contact carries; the whole pin's top pushed down 1 um instead."""
    L, H, C = R + 10, depth + 10, 3 * R + 30
    commands = [D.rect("s1", "XY", 0 if quarter else -L, 0 if quarter else -L, L, L, "a"), D.ext("e2", "s1", "body3", "new", H),
                D.circle("s3", "wp1", 0, 0, R, "h"), D.ext("e4", "s3", "body3", "cut", depth),
                D.circle("s5", "wp1", 0, 0, R, "p"), D.ext("e6", "s5", "body8", "new", depth)]
    if fillet:
        _, table = _replayed(commands, [D.wp(1, H - depth)])
        find = _finder(table)
        for body, k, where in (("body8", 50, "/e6/"), ("body3", 52, "/e4/")):
            floor = find(body, axis=2, value=H - depth, where=where)[0]
            commands.append({"op": "fillet", "id": f"fillet{k}", "body": body, "radius": fillet,
                             "edges": [{"id": f"e{k + 1}", "faces": [floor, find(body, "cylinder")[0]]}]})
    n = 10
    for box in ((-C, -C, C, 0), (-C, -C, 0, C)) if quarter else ():
        commands += [D.rect(f"s{n}", "XY", *box, f"q{n}"), D.ext(f"e{n + 1}", f"s{n}", "body8", "cut", 3 * H)]
        n += 2
    doc, table = _replayed(commands, [D.wp(1, H - depth)])
    find = _finder(table)
    conditions = [dict(kind="fixed", faces=find("body3", axis=2, value=0.0))]
    if quarter:
        conditions.append(dict(kind="pressure", pa=1e7, faces=find("body8", axis=2, value=H)))
        conditions += [
            dict(kind="displacement", dx=0, faces=find("body3", axis=0, value=0.0) + find("body8", axis=0, value=0.0)),
            dict(kind="displacement", dy=0, faces=find("body3", axis=1, value=0.0) + find("body8", axis=1, value=0.0))]
    else:               # the whole pin pushed 1 um down at its top and held across its axis there, so that it cannot turn
        conditions.append(dict(kind="displacement", dx=0, dy=0, dz=-0.001, faces=find("body8", axis=2, value=H)))
    return _with(doc, conditions, order), None


def cone(order, r=3.0, height=10.0, quarter=True):
    """A whole cone of base radius r seated point first in a conical seat, a quarter (revolved 90 degrees) or whole;
    1 MPa on the quarter's base (its normal force is the load over the sine of its half angle), the whole one's base
    pushed down 1 um instead."""
    top = height + 2
    commands = [D.rect("s1", "XY", 0, 0, 2 * r, top, "a"), D.rev("v2", "s1", "body3"),
                polygon("s3", [(0, 2), (r, top), (0, top)], "t"), D.rev("v4", "s3", "body3", "cut"),
                polygon("s5", [(0, 2), (r, top), (0, top)], "u"), D.rev("v6", "s5", "body8")]
    for c in commands:
        if c["op"] == "revolve" and quarter:
            c["angle"] = 90
    doc, table = _replayed(commands)
    find = _finder(table)
    conditions = [dict(kind="fixed", faces=find("body3", axis=1, value=0.0))]
    if quarter:
        conditions.append(dict(kind="pressure", pa=1e6, faces=find("body8", axis=1, value=top)))
        conditions += [
            dict(kind="displacement", dx=0, faces=find("body3", axis=0, value=0.0) + find("body8", axis=0, value=0.0)),
            dict(kind="displacement", dz=0, faces=find("body3", axis=2, value=0.0) + find("body8", axis=2, value=0.0))]
    else:              # the whole cone pushed 1 um down at its base and held across its axis there, so that it cannot turn
        conditions.append(dict(kind="displacement", dx=0, dy=-0.001, dz=0, faces=find("body8", axis=1, value=top)))
    return _with(doc, conditions, order), None


def slender_cone(order, r=0.5, height=3.0, neck=0.5, wider=1.0, load_n=None, push_mm=None, seat_top=None):
    """A whole slender cone of radius r and ``height``, tip down at the origin in a conical seat whose outer radius is
    ``wider`` more than r (y from -1 to ``height``), with a collar of radius r and height ``neck`` on it, both revolved
    through 360 degrees (the registered slender cone's shape: r 0.5, 3 mm long, 0.5 mm collar, seat 1 mm wider). The
    seat's bottom held, the collar's side held across the axis (dx = dz = 0: it stops the turn about the axis and takes
    no force along it), and either ``load_n`` N spread on the collar's top or the top pushed ``push_mm`` down. Returns
    (document, load) with load the force along the axis the contact carries where it is given, else None; the normal
    force times the sine of the half angle atan(r / height) is the contact's force along the axis. ``seat_top``: the
    height at which the seat ends (``height`` when None), so that only the cone's tip lies in it."""
    top = height + neck
    outer = r + wider
    rim = height if seat_top is None else seat_top
    commands = [polygon("s1", [(0, -1), (outer, -1), (outer, rim), (r * rim / height, rim), (0, 0)], "a"),
                D.rev("v2", "s1", "body3"),
                polygon("s3", [(0, 0), (r, height), (r, top), (0, top)], "c"), D.rev("v4", "s3", "body8")]
    doc, table = _replayed(commands)
    find = _finder(table)
    conditions = [dict(kind="fixed", faces=find("body3", axis=1, value=-1.0)),
                  dict(kind="displacement", dx=0, dz=0, faces=find("body8", "cylinder"))]
    if load_n is not None:
        conditions.append(dict(kind="pressure", pa=load_n / (math.pi * (r * 1e-3) ** 2),
                               faces=find("body8", axis=1, value=top)))
    else:
        conditions.append(dict(kind="displacement", dy=-push_mm, faces=find("body8", axis=1, value=top)))
    return _with(doc, conditions, order), load_n


def tube_in_ring(order, length=10.0, ring_start=0.0):
    """A tube (r 3 to 5 mm, y 0 to ``length``) in a ring (r 5 to 8 mm, y ``ring_start`` to ``length``), both revolved
    through 360 degrees, 1 MPa inside the tube, each held at its own bottom end (y = 0 and y = ``ring_start``): with
    ``ring_start`` 0 the contact's bottom row lies where both bodies are held. Returns (document, None)."""
    commands = [polygon("s1", [(3, 0), (5, 0), (5, length), (3, length)], "t"), D.rev("v2", "s1", "body3"),
                polygon("s3", [(5, ring_start), (8, ring_start), (8, length), (5, length)], "r"),
                D.rev("v4", "s3", "body8")]
    doc, table = _replayed(commands)
    find = _finder(table)
    conditions = [dict(kind="fixed", faces=find("body3", axis=1, value=0.0) + find("body8", axis=1, value=ring_start)),
                  dict(kind="pressure", pa=1e6, faces=["body3/v2/s1/side/tl3"])]
    return _with(doc, conditions, order), None


def quarter_disc_on_plate(order, R=10.0):
    """A quarter cylinder R standing on a plate, its flat base the contact (a flat face with a round rim); 1 MPa on
    its top, which the contact carries."""
    C = 4 * R
    commands = [D.rect("s1", "XY", 0, 0, 2 * R, 2 * R, "a"), D.ext("e2", "s1", "body3", "new", 5),
                D.circle("s3", "wp1", 0, 0, R, "c"), D.ext("e4", "s3", "body8", "new", 10)]
    n = 10
    for box in ((-C, -C, C, 0), (-C, -C, 0, C)):
        commands += [D.rect(f"s{n}", "XY", *box, f"q{n}"), D.ext(f"e{n + 1}", f"s{n}", "body8", "cut", 40)]
        n += 2
    doc, table = _replayed(commands, [D.wp(1, 5)])
    find = _finder(table)
    conditions = [dict(kind="fixed", faces=find("body3", axis=2, value=0.0)),
                  dict(kind="pressure", pa=1e6, faces=find("body8", axis=2, value=15.0)),
                  dict(kind="displacement", dx=0, faces=find("body3", axis=0, value=0.0) + find("body8", axis=0, value=0.0)),
                  dict(kind="displacement", dy=0, faces=find("body3", axis=1, value=0.0) + find("body8", axis=1, value=0.0))]
    return _with(doc, conditions, order), None


def half_washer(order, a=3.0, b=10.0):
    """A half washer a..b mm on a plate, its flat face the contact (round rims inside and out); 1 MPa on its top,
    which the contact carries; the washer held along x and y on its cut faces."""
    sketch = D.half_annulus("s3", a, b, "w")
    sketch["plane"] = "wp1"
    doc, table = _replayed([D.rect("s1", "XY", -15, -15, 15, 15, "a"), D.ext("e2", "s1", "body3", "new", 5),
                            sketch, D.ext("e4", "s3", "body8", "new", 10)], [D.wp(1, 5)])
    find = _finder(table)
    conditions = [dict(kind="fixed", faces=find("body3", axis=2, value=0.0)),
                  dict(kind="pressure", pa=1e6, faces=find("body8", axis=2, value=15.0)),
                  dict(kind="displacement", dx=0, dy=0, faces=find("body8", axis=0, value=0.0))]
    return _with(doc, conditions, order), None


def ball_seat(order, r=5.0):
    """A half ball of radius r sunk in a spherical seat, its flat top flush with the seat's, a quarter (revolved 90
    degrees); 1 MPa on its top, which the contact carries."""
    ball = D.half_annulus("s3", 0.0, r, "b")
    seat = D.half_annulus("s5", 0.0, r, "c")
    commands = [D.rect("s1", "XY", 0, -2 * r, 2 * r, 0, "a"), D.rev("v2", "s1", "body3"),
                seat, D.rev("v6", "s5", "body3", "cut"), ball, D.rev("v4", "s3", "body8"),
                D.rect("s7", "XY", 0, 0, 2 * r, 2 * r, "d"), D.rev("v8", "s7", "body8", "cut")]
    for c in commands:
        if c["op"] == "revolve":
            c["angle"] = 90
    doc, table = _replayed(commands)
    find = _finder(table)
    conditions = [dict(kind="fixed", faces=find("body3", axis=1, value=-2 * r)),
                  dict(kind="pressure", pa=1e6, faces=find("body8", axis=1, value=0.0)),
                  dict(kind="displacement", dx=0, faces=find("body3", axis=0, value=0.0) + find("body8", axis=0, value=0.0)),
                  dict(kind="displacement", dz=0, faces=find("body3", axis=2, value=0.0) + find("body8", axis=2, value=0.0))]
    return _with(doc, conditions, order), None


def torus_in_groove(order, R=6.0, r=2.0):
    """A half ring (a torus of radii R and r cut at its middle plane) in a groove of its own shape, its flat top flush
    with the groove's, a quarter; 1 MPa on its top, which the contact carries."""
    def ring(sid, pre):
        return D.circle(sid, "XY", R, 0, r, pre)
    commands = [D.rect("s1", "XY", 0, -2 * r - 2, R + r + 4, 0, "a"), D.rev("v2", "s1", "body3"),
                ring("s5", "c"), D.rev("v6", "s5", "body3", "cut"), ring("s3", "b"), D.rev("v4", "s3", "body8"),
                D.rect("s7", "XY", 0, 0, R + r + 4, 2 * r + 2, "d"), D.rev("v8", "s7", "body8", "cut")]
    for c in commands:
        if c["op"] == "revolve":
            c["angle"] = 90
    doc, table = _replayed(commands)
    find = _finder(table)
    conditions = [dict(kind="fixed", faces=find("body3", axis=1, value=-2 * r - 2)),
                  dict(kind="pressure", pa=1e6, faces=find("body8", axis=1, value=0.0)),
                  dict(kind="displacement", dx=0, faces=find("body3", axis=0, value=0.0) + find("body8", axis=0, value=0.0)),
                  dict(kind="displacement", dz=0, faces=find("body3", axis=2, value=0.0) + find("body8", axis=2, value=0.0))]
    return _with(doc, conditions, order), None


def free_form(order):
    """A plug lofted from a circle of radius 5 to one of 4 over 10 mm (a cone stored as a B-spline face, so free-form)
    in a hole cut by the same loft through a block; 1 MPa on its wide end, which the contact carries: the plug's face
    takes its triangles' normals."""
    def section(sid, plane, radius, pre):
        return D.circle(sid, plane, 0, 0, radius, pre)

    def loft(lid, a, b, body, operation):
        return {"op": "loft", "id": lid, "body": body, "operation": operation, "sections": [{"sketch": a}, {"sketch": b}]}
    commands = [D.rect("s1", "XY", -10, -10, 10, 10, "a"), D.ext("e2", "s1", "body3", "new", 10),
                section("s3", "XY", 5, "p"), section("s4", "wp1", 4, "q"), loft("l5", "s3", "s4", "body3", "cut"),
                section("s6", "XY", 5, "r"), section("s7", "wp1", 4, "t"), loft("l8", "s6", "s7", "body8", "new")]
    doc, table = _replayed(commands, [D.wp(1, 10)])
    find = _finder(table)
    conditions = [dict(kind="fixed", faces=find("body3", axis=2, value=10.0)),
                  dict(kind="pressure", pa=1e6, faces=[f["reference"] for f in table["body8"]
                                                       if abs(f["centroid_mm"][2]) < 1e-6])]
    return _with(doc, conditions, order), None


def shallow_arc(order, R=200.0, W=20.0):
    import test_studio_cad_v17_contact as T
    doc = T.shallow_arc(R, W, 1)
    doc["studies"] = [_study(order)]
    return doc, None


SHAPES = {"tilted_plane": tilted_plane, "rotated_instances": rotated_instances, "shallow_arc": shallow_arc,
          "narrow_band_pin": lambda order: pin(order, R=20.0, depth=2.0), "cone_tip": cone,
          "whole_cone_tip": lambda order: cone(order, quarter=False),
          "whole_drill_tip": lambda order: cone(order, r=5.0, height=5.0 / math.tan(math.radians(59.0)), quarter=False),
          "whole_narrow_band_pin": lambda order: pin(order, R=20.0, depth=2.0, quarter=False),
          "tiny_fillet_R3": lambda order: pin(order, R=3.0, depth=3.0, fillet=0.04),
          "tiny_fillet_R5": lambda order: pin(order, R=5.0, depth=5.0, fillet=0.02),
          "tiny_fillet_R6": lambda order: pin(order, R=6.0, depth=6.0, fillet=0.03),
          "large_fillet_coarse": lambda order: pin(order, R=10.0, depth=10.0, fillet=3.0),
          "wide_pin_R200": lambda order: pin(order, R=200.0, depth=2.0),
          "small_fillet": lambda order: pin(order, R=10.0, depth=10.0, fillet=0.2), "ball_seat": ball_seat,
          "torus": torus_in_groove, "free_form": free_form, "round_rim_disc": quarter_disc_on_plate,
          "round_rim_washer": half_washer}
