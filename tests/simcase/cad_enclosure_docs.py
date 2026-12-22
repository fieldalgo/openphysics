# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CAD documents of a part inside an air or fluid body that shares its faces (stage 8d's enclosing
domains): the enclosure is a box or sphere cut by the part's shape (an extrusion cut, or a boolean cut
by a copy of the part), and the part is its own body filling the cut. Sketches are fully fixed by
coordinate, radius and diameter constraints, so the geometry is exact."""

def rect(sid, plane, x0, y0, x1, y1, pre):
    P = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    pts = [{"id": f"{pre}{i}", "xy": [x + 0.01 * (i % 2), y - 0.01]} for i, (x, y) in enumerate(P)]
    lines = [{"id": f"{pre}l{i}", "start": f"{pre}{i}", "end": f"{pre}{(i + 1) % 4}"} for i in range(4)]
    cons = []
    for i, (x, y) in enumerate(P):
        cons += [{"id": f"{pre}x{i}", "kind": "coordinate", "point": f"{pre}{i}", "axis": "x", "value": x},
                 {"id": f"{pre}y{i}", "kind": "coordinate", "point": f"{pre}{i}", "axis": "y", "value": y}]
    return {"op": "sketch", "id": sid, "plane": plane, "points": pts, "lines": lines, "arcs": [], "circles": [], "constraints": cons}

def circle(sid, plane, cx, cy, r, pre):
    return {"op": "sketch", "id": sid, "plane": plane, "points": [{"id": f"{pre}c", "xy": [cx + 0.01, cy]}], "lines": [], "arcs": [],
                "circles": [{"id": f"{pre}rim", "center": f"{pre}c", "r": r * 0.97}],
                "constraints": [{"id": f"{pre}cx", "kind": "coordinate", "point": f"{pre}c", "axis": "x", "value": cx},
                             {"id": f"{pre}cy", "kind": "coordinate", "point": f"{pre}c", "axis": "y", "value": cy},
                             {"id": f"{pre}d", "kind": "diameter", "curve": f"{pre}rim", "value": 2 * r}]}

def half_annulus(sid, r_in, r_out, pre):
    """Half annulus (or half disk when r_in is 0) on XY about the y axis, for a 360 revolve (the
    constraints of the corpus's shell fixture)."""
    pts = [{"id": f"{pre}o", "xy": [0.02, -0.01]}, {"id": f"{pre}ot", "xy": [-0.1, r_out * 0.98]}, {"id": f"{pre}ob", "xy": [0.1, -r_out * 1.02]}]
    arcs = [{"id": f"{pre}outer", "center": f"{pre}o", "start": f"{pre}ob", "end": f"{pre}ot"}]
    cons = [{"id": f"{pre}org", "kind": "origin", "point": f"{pre}o"}, {"id": f"{pre}ro", "kind": "radius", "curve": f"{pre}outer", "value": r_out}]
    if r_in > 0:
        pts += [{"id": f"{pre}it", "xy": [0.1, r_in * 1.03]}, {"id": f"{pre}ib", "xy": [-0.1, -r_in * 0.97]}]
        arcs.append({"id": f"{pre}inner", "center": f"{pre}o", "start": f"{pre}ib", "end": f"{pre}it"})
        lines = [{"id": f"{pre}lt", "start": f"{pre}it", "end": f"{pre}ot"}, {"id": f"{pre}lb", "start": f"{pre}ob", "end": f"{pre}ib"}]
        cons += [{"id": f"{pre}ri", "kind": "radius", "curve": f"{pre}inner", "value": r_in},
                 {"id": f"{pre}vt", "kind": "vertical", "line": f"{pre}lt"}, {"id": f"{pre}vb", "kind": "vertical", "line": f"{pre}lb"},
                 {"id": f"{pre}itx", "kind": "coordinate", "point": f"{pre}it", "axis": "x", "value": 0},
                 {"id": f"{pre}ibx", "kind": "coordinate", "point": f"{pre}ib", "axis": "x", "value": 0}]
    else:
        lines = [{"id": f"{pre}ax", "start": f"{pre}ot", "end": f"{pre}ob"}]
        cons += [{"id": f"{pre}v", "kind": "vertical", "line": f"{pre}ax"},
                 {"id": f"{pre}otx", "kind": "coordinate", "point": f"{pre}ot", "axis": "x", "value": 0}]
    return {"op": "sketch", "id": sid, "plane": "XY", "points": pts, "lines": lines, "arcs": arcs, "circles": [], "constraints": cons}

def doc(commands, workplanes=()):
    return {"format": "openphysics-cad", "version": 5, "name": "stage8", "unit": "mm", "next_id": 100,
            "workplanes": list(workplanes), "commands": commands, "conditions": []}

def wp(i, z):
    return {"id": f"wp{i}", "origin": [0, 0, z], "x_axis": [1, 0, 0], "normal": [0, 0, 1]}

def ext(eid, sk, body, op, depth):
    return {"op": "extrude", "id": eid, "sketch": sk, "body": body, "operation": op, "depth": depth, "flip": False}

def rev(rid, sk, body, op="new"):
    return {"op": "revolve", "id": rid, "sketch": sk, "body": body, "operation": op, "axis": "y", "angle": 360, "flip": False}

def box_in_box(L=20.0, a=10.0):
    """Air box L^3 with a cube a^3 cut out at its centre (extrude cut), and the cube as its own body."""
    m = (L - a) / 2
    return doc([rect("s1", "XY", 0, 0, L, L, "A"), ext("e2", "s1", "body3", "new", L),
                rect("s4", "wp10", m, m, L - m, L - m, "B"), ext("e5", "s4", "body3", "cut", a),
                rect("s6", "wp10", m, m, L - m, L - m, "C"), ext("e7", "s6", "body8", "new", a)], [wp(10, m)])

def box_in_box_boolean(L=20.0, a=10.0):
    """The same by a boolean: the cube, a copy of it, the air box, the air box cut by the copy."""
    m = (L - a) / 2
    return doc([rect("s1", "XY", 0, 0, L, L, "A"), ext("e2", "s1", "body3", "new", L),
                rect("s4", "wp10", m, m, L - m, L - m, "B"), ext("e5", "s4", "body6", "new", a),
                rect("s6", "wp10", m, m, L - m, L - m, "C"), ext("e7", "s6", "body8", "new", a),
                {"op": "boolean", "id": "b9", "body": "body3", "operation": "cut", "tools": ["body6"]}], [wp(10, m)])

def sphere_in_sphere(a=5.0, b=10.0):
    """A solid sphere of radius a and a spherical shell a..b around it (two revolves)."""
    return doc([half_annulus("s1", 0.0, a, "P"), rev("r2", "s1", "body3"),
                half_annulus("s4", a, b, "Q"), rev("r5", "s4", "body6")])

def cylinder_in_box(L=20.0, r=3.0, hgt=10.0):
    m = (L - hgt) / 2
    return doc([rect("s1", "XY", 0, 0, L, L, "A"), ext("e2", "s1", "body3", "new", L),
                circle("s4", "wp10", L / 2, L / 2, r, "B"), ext("e5", "s4", "body3", "cut", hgt),
                circle("s6", "wp10", L / 2, L / 2, r, "C"), ext("e7", "s6", "body8", "new", hgt)], [wp(10, m)])

def pipe_with_core(R=5.0, r=3.0, length=20.0):
    """A pipe (cylinder R with bore r, through) and the fluid core filling the bore (internal cavity)."""
    return doc([circle("s1", "XY", 0, 0, R, "A"), ext("e2", "s1", "body3", "new", length),
                circle("s4", "XY", 0, 0, r, "B"), ext("e5", "s4", "body3", "cut", length),
                circle("s6", "XY", 0, 0, r, "C"), ext("e7", "s6", "body8", "new", length)])

CASES = {"box_in_box": box_in_box, "box_in_box_boolean": box_in_box_boolean, "sphere_in_sphere": sphere_in_sphere,
         "cylinder_in_box": cylinder_in_box, "pipe_with_core": pipe_with_core}

def sphere_in_sphere_boolean(a=5.0, b=10.0):
    """Air = solid sphere b cut by a copy of the solid sphere a; the part is the sphere a."""
    return doc([half_annulus("s1", 0.0, a, "P"), rev("r2", "s1", "body3"),
                half_annulus("s4", 0.0, b, "Q"), rev("r5", "s4", "body6"),
                half_annulus("s7", 0.0, a, "R"), rev("r8", "s7", "body9"),
                {"op": "boolean", "id": "b10", "body": "body6", "operation": "cut", "tools": ["body9"]}])

def box_in_sphere(R=20.0, a=10.0):
    """Air sphere R around a cube a centred at the origin (a boolean cut by a copy of the cube)."""
    h = a / 2
    return doc([half_annulus("s1", 0.0, R, "Q"), rev("r2", "s1", "body3"),
                rect("s4", "wp10", -h, -h, h, h, "B"), ext("e5", "s4", "body6", "new", a),
                rect("s6", "wp10", -h, -h, h, h, "C"), ext("e7", "s6", "body8", "new", a),
                {"op": "boolean", "id": "b9", "body": "body3", "operation": "cut", "tools": ["body6"]}], [wp(10, -h)])

def two_parts_in_box(L=30.0, a=8.0, gap=2.0):
    """Two cubes a, gap apart, in an air box L (two cuts)."""
    x0 = (L - 2 * a - gap) / 2; m = (L - a) / 2
    return doc([rect("s1", "XY", 0, 0, L, L, "A"), ext("e2", "s1", "body3", "new", L),
                rect("s4", "wp10", x0, m, x0 + a, m + a, "B"), ext("e5", "s4", "body3", "cut", a),
                rect("s6", "wp10", x0 + a + gap, m, x0 + 2 * a + gap, m + a, "C"), ext("e7", "s6", "body3", "cut", a),
                rect("s8", "wp10", x0, m, x0 + a, m + a, "D"), ext("e9", "s8", "body11", "new", a),
                rect("s12", "wp10", x0 + a + gap, m, x0 + 2 * a + gap, m + a, "E"), ext("e13", "s12", "body14", "new", a)], [wp(10, m)])

def part_on_floor(L=20.0, a=10.0):
    """A cube standing on the air box's floor: its bottom is exterior, its other faces shared."""
    m = (L - a) / 2
    return doc([rect("s1", "XY", 0, 0, L, L, "A"), ext("e2", "s1", "body3", "new", L),
                rect("s4", "XY", m, m, L - m, L - m, "B"), ext("e5", "s4", "body3", "cut", a),
                rect("s6", "XY", m, m, L - m, L - m, "C"), ext("e7", "s6", "body8", "new", a)])

def part_overlapping(L=20.0, a=10.0, d=0.1):
    """The cube d larger than the cavity on each side: the bodies overlap."""
    m = (L - a) / 2
    return doc([rect("s1", "XY", 0, 0, L, L, "A"), ext("e2", "s1", "body3", "new", L),
                rect("s4", "wp10", m, m, L - m, L - m, "B"), ext("e5", "s4", "body3", "cut", a),
                rect("s6", "wp11", m - d, m - d, L - m + d, L - m + d, "C"), ext("e7", "s6", "body8", "new", a + 2 * d)],
               [wp(10, m), wp(11, m - d)])

def part_smaller(L=20.0, a=10.0, d=0.1):
    """The cube d smaller than the cavity on each side: a gap of d between the bodies."""
    m = (L - a) / 2
    return doc([rect("s1", "XY", 0, 0, L, L, "A"), ext("e2", "s1", "body3", "new", L),
                rect("s4", "wp10", m, m, L - m, L - m, "B"), ext("e5", "s4", "body3", "cut", a),
                rect("s6", "wp11", m + d, m + d, L - m - d, L - m - d, "C"), ext("e7", "s6", "body8", "new", a - 2 * d)],
               [wp(10, m), wp(11, m + d)])

CASES.update(sphere_in_sphere_boolean=sphere_in_sphere_boolean, box_in_sphere=box_in_sphere,
             two_parts_in_box=two_parts_in_box, part_on_floor=part_on_floor, part_overlapping=part_overlapping,
             part_smaller=part_smaller)
