# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small IGES 5.3 Fixed ASCII files written card by card for the stage 8b tests.

An axis-aligned box as a manifold solid B-rep (type 186): a vertex list (502), lines (110), an edge
list (504), one plane (190, with its point 116 and directions 123) and one loop (508) per face (510),
and a shell (514) whose face list can be given in any order. Options: the unit flag of Global field
14, the model space scale of Global field 13, a translation (124) on the solid, the form letter of the
first line, and conic arcs (104) of form 0 that no face uses. Each face is returned with its
directory entry (DE) number and its outward normal, so a test can tell which 510 a face of the
imported solid came from. ``assembly`` writes boxes inside subfigures (308, 408) and a group (402).
"""

import math

UNITS = {"mm": (2, "MM"), "in": (1, "IN"), "m": (6, "M")}


def _hollerith(s):
    return f"{len(s)}H{s}"


def _free(params, delim=",", rdelim=";"):
    return delim.join(str(p) for p in params) + rdelim


#: How a test file reads a surface of revolution (120) under a mirror frame, which only an outside file can
#: settle: "kept", the side face's loop and shell flag as the surface's points and the kernel's restatement
#: (turning right-handed about the mapped axis) give them, the form OCCT-written files read best in;
#: "flipped", as if the mirror also turned the surface's u and natural normal, the loop running the other
#: way and the shell using the face reversed.
MIRROR_FORMS = ("kept", "flipped")


def _mirrors(rows):
    """Whether 3 x 4 ``rows`` of a 124 mirror (the determinant of their 3 x 3 part is negative)."""
    if rows is None:
        return False
    r = [row[:3] for row in rows]
    det = (r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1]) - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
           + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]))
    return det < 0


def _section(lines, letter, zeros=False):
    return [f"{text:<72}{letter}{k + 1:0>7}" if zeros else f"{text:<72}{letter}{k + 1:>7}" for k, text in enumerate(lines)]


def _wrap(text, width):
    return [text[i:i + width] for i in range(0, len(text), width)] or [""]


class Writer:
    def __init__(self):
        self.entities = []                  # (type, form, params, transform DE)

    def add(self, typ, params, form=0, xform=0, color=0):
        """``color``: the directory entry's colour number (1 to 8, IGES 5.3's black to white), 0 for none."""
        self.entities.append((typ, form, params, xform, color))
        return 2 * len(self.entities) - 1   # the DE sequence number

    def text(self, units="mm", scale=1.0, first_letter="S", name="box.igs", zeros=False):
        """The file's cards; ``zeros`` writes the sequence numbers of columns 74 to 80 with leading zeros
        (``S0000001``) instead of blanks (``S      1``), as many writers do."""
        flag, label = UNITS[units]
        start = _section(["OpenPhysics stage 8b test file"], "S", zeros)
        if first_letter != "S":
            start[0] = start[0][:72] + first_letter + start[0][73:]
        g = [_hollerith(","), _hollerith(";"), _hollerith("OpenPhysics"), _hollerith(name),
             _hollerith("OpenPhysics"), _hollerith("test"), 32, 38, 6, 308, 15, _hollerith(name),
             repr(float(scale)), flag, _hollerith(label), 1, 1.0, _hollerith("20261222.000000"),
             1e-6, 1000.0, _hollerith(""), _hollerith(""), 11, 0, _hollerith("20261222.000000")]
        glob = _section(_wrap(_free(g), 72), "G", zeros)
        directory, parameters = [], []
        for k, (typ, form, params, xform, color) in enumerate(self.entities):
            seq = 2 * k + 1
            data = _wrap(_free([typ] + list(params)), 64)
            first = len(parameters) + 1
            for line in data:
                parameters.append(f"{line:<64}{seq:>8}")
            d1 = f"{typ:>8}{first:>8}{0:>8}{0:>8}{0:>8}{0:>8}{xform:>8}{0:>8}{'00000000':>8}"
            d2 = f"{typ:>8}{0:>8}{color:>8}{len(data):>8}{form:>8}{'':>8}{'':>8}{'':>8}{0:>8}"
            directory += [d1, d2]
        dsec = _section(directory, "D", zeros)
        psec = [f"{line}P{k + 1:0>7}" if zeros else f"{line}P{k + 1:>7}" for k, line in enumerate(parameters)]
        n = "0>7" if zeros else ">7"
        term = f"S{len(start):{n}}G{len(glob):{n}}D{len(dsec):{n}}P{len(psec):{n}}"
        lines = start + glob + dsec + psec + [f"{term:<72}T{1:{n}}"]
        return "\n".join(lines) + "\n"


def box(size=(20.0, 10.0, 5.0), order=None, translate=None, rotation=None, conics=(), vertex_shift=None,
        face_colors=None, **text_options):
    """``(text, faces)``: the box [0, a] x [0, b] x [0, c] (before ``translate``), its shell listing
    the faces in ``order`` (indices into the six faces: -x, +x, -y, +y, -z, +z; default as listed),
    placed by a 124 of ``rotation`` (3 x 3 rows, default the identity) and ``translate`` when either is given;
    ``faces`` maps each face's 510 DE number to its outward normal. ``conics``: (A, B, C) triples
    written as unused conic arcs of form 0. ``vertex_shift``: (index, (dx, dy, dz)) moves one vertex of the
    vertex list (502) off the lines that end there, which stay where they were. ``face_colors``: {side index:
    colour number} given to those faces' 510 entries."""
    w = Writer()
    xform = 0
    if translate is not None or rotation is not None:
        t = translate or (0.0, 0.0, 0.0)
        r = rotation or ((1, 0, 0), (0, 1, 0), (0, 0, 1))
        xform = w.add(124, [x for i in range(3) for x in (*r[i], t[i])])
    solid, faces = _brep_box(w, size, order, xform, vertex_shift, face_colors)
    for A, B, C in conics:
        w.add(104, [A, B, C, 0, 0, -1.0, 0, 1.0, 0, 1.0, 0], form=0)
    return w.text(**text_options), dict(solid=solid, faces=faces)


def _brep_box(w, size, order=None, xform=0, vertex_shift=None, face_colors=None):
    """The box [0, a] x [0, b] x [0, c] as a 186 in ``w``, placed by the 124 ``xform`` (0: none):
    ``(solid DE, {510 DE: outward normal})``."""
    a, b, c = size
    verts = [(x, y, z) for z in (0, c) for y in (0, b) for x in (0, a)]
    listed = [list(p) for p in verts]
    if vertex_shift is not None:
        k, d = vertex_shift
        listed[k] = [a + b for a, b in zip(listed[k], d)]
    vl = w.add(502, [len(verts)] + [v for p in listed for v in p], form=1)
    idx = {p: i + 1 for i, p in enumerate(verts)}
    edges, lines = {}, []
    for p in verts:
        for d in range(3):
            q = list(p)
            if q[d] == 0:
                q[d] = size[d]
                q = tuple(q)
                lines.append((p, q))
    line_de = [w.add(110, list(p) + list(q)) for p, q in lines]
    for k, (p, q) in enumerate(lines):
        edges[frozenset((p, q))] = k + 1
    params = [len(lines)]
    for de, (p, q) in zip(line_de, lines):
        params += [de, vl, idx[p], vl, idx[q]]
    el = w.add(504, params, form=1)
    sides = [(0, 0, -1.0), (0, size[0], 1.0), (1, 0, -1.0), (1, size[1], 1.0), (2, 0, -1.0), (2, size[2], 1.0)]
    faces, face_de = {}, []
    for axis, at, sign in sides:
        normal = [0.0, 0.0, 0.0]
        normal[axis] = sign
        u, v = [(axis + 1) % 3, (axis + 2) % 3] if sign > 0 else [(axis + 2) % 3, (axis + 1) % 3]
        point = [0.0, 0.0, 0.0]
        point[axis] = at
        ref = [0.0, 0.0, 0.0]
        ref[u] = 1.0
        pt = w.add(116, point)
        nd = w.add(123, normal)
        rd = w.add(123, ref)
        plane = w.add(190, [pt, nd, rd], form=1)
        corners = []
        for du, dv in ((0, 0), (1, 0), (1, 1), (0, 1)):
            q = list(point)
            q[u] = size[u] * du
            q[v] = size[v] * dv
            corners.append(tuple(q))
        loop = [4]
        for k in range(4):
            p, q = corners[k], corners[(k + 1) % 4]
            e = edges[frozenset((p, q))]
            forward = 1 if lines[e - 1] == (p, q) else 0
            loop += [0, el, e, forward, 0]
        lp = w.add(508, loop, form=1)
        f = w.add(510, [plane, 1, 1, lp], form=1, color=(face_colors or {}).get(len(face_de), 0))
        faces[f] = tuple(normal)
        face_de.append(f)
    order = list(range(6)) if order is None else list(order)
    shell = w.add(514, [6] + [x for k in order for x in (face_de[k], 1)], form=1)
    return w.add(186, [shell, 1, 0], xform=xform), faces


def assembly(instance_transform=None, plate_vertex_shift=None, **text_options):
    """``(text, made)``: a fixture of a plate and two pegs, and one loose box outside it.

    The plate (20 x 10 x 5) and the peg (4 x 4 x 4) are each a 186 inside a subfigure definition (308,
    named "Plate" and "Peg"); singular subfigure instances (408) place the plate at the origin and the
    peg at (2, 3, 5) and (14, 3, 5), so one peg solid is used twice; an associativity of form 7 (402)
    named "Fixture" groups the three instances. A third box (1 x 1 x 1), placed by a 124 at (100, 0, 0),
    belongs to no group. ``made`` gives the DE numbers and each placed solid's box ``(min, max)`` by
    name: "plate", "peg 1", "peg 2" and "loose". ``instance_transform``: 3 x 4 rows of a 124 that the
    second peg's instance (408) uses as its own transform. ``plate_vertex_shift``: as ``box``'s
    ``vertex_shift``, on the plate."""
    w = Writer()
    plate, _ = _brep_box(w, (20.0, 10.0, 5.0), vertex_shift=plate_vertex_shift)
    peg, _ = _brep_box(w, (4.0, 4.0, 4.0))
    plate_def = w.add(308, [0, _hollerith("Plate"), 1, plate])
    peg_def = w.add(308, [0, _hollerith("Peg"), 1, peg])
    placed = [w.add(408, [plate_def, 0.0, 0.0, 0.0, 1.0]),
              w.add(408, [peg_def, 2.0, 3.0, 5.0, 1.0]),
              w.add(408, [peg_def, 14.0, 3.0, 5.0, 1.0],
                    xform=w.add(124, [x for row in instance_transform for x in row]) if instance_transform else 0)]
    # the group's name: a name property (406 form 15) behind its member list, no back pointers
    name = w.add(406, [1, _hollerith("Fixture")], form=15)
    fixture = w.add(402, [len(placed)] + placed + [0, 1, name], form=7)
    loose_at = w.add(124, [1, 0, 0, 100.0, 0, 1, 0, 0.0, 0, 0, 1, 0.0])
    loose, _ = _brep_box(w, (1.0, 1.0, 1.0), xform=loose_at)
    boxes = {"plate": ((0, 0, 0), (20, 10, 5)), "peg 1": ((2, 3, 5), (6, 7, 9)), "peg 2": ((14, 3, 5), (18, 7, 9)),
             "loose": ((100, 0, 0), (101, 1, 1))}
    return w.text(**text_options), dict(plate=plate, peg=peg, loose=loose, fixture=fixture, boxes=boxes)


def sewn_box(size=(20.0, 10.0, 5.0), leave_out=None, **text_options):
    """``(text, surfaces)``: the same box as six trimmed planes (144) and no B-rep: each a plane (190)
    bounded by a curve on the surface (142) whose model-space curve is a composite (102) of four lines
    (110), the sides meeting at shared corners so that the kernel sews them into a closed shell.
    ``leave_out``: the index of a side (0 to 5) not written, so that the shell does not close.
    ``surfaces`` lists the 144 DE numbers."""
    w = Writer()
    sides = [(0, 0, -1.0), (0, size[0], 1.0), (1, 0, -1.0), (1, size[1], 1.0), (2, 0, -1.0), (2, size[2], 1.0)]
    surfaces = []
    for k_side, (axis, at, sign) in enumerate(sides):
        if k_side == leave_out:
            continue
        normal = [0.0, 0.0, 0.0]
        normal[axis] = sign
        u, v = [(axis + 1) % 3, (axis + 2) % 3] if sign > 0 else [(axis + 2) % 3, (axis + 1) % 3]
        point = [0.0, 0.0, 0.0]
        point[axis] = at
        ref = [0.0, 0.0, 0.0]
        ref[u] = 1.0
        plane = w.add(190, [w.add(116, point), w.add(123, normal), w.add(123, ref)], form=1)
        corners = []
        for du, dv in ((0, 0), (1, 0), (1, 1), (0, 1)):
            q = list(point)
            q[u] = size[u] * du
            q[v] = size[v] * dv
            corners.append(q)
        lines = [w.add(110, corners[k] + corners[(k + 1) % 4]) for k in range(4)]
        composite = w.add(102, [4] + lines)
        curve = w.add(142, [0, plane, 0, composite, 2])
        surfaces.append(w.add(144, [plane, 1, 0, curve]))
    return w.text(**text_options), surfaces


def revolved_cylinder(radius=5.0, height=10.0, frame=None, placement=None, mirror_form="kept", **text_options):
    """``(text, made)``: a closed cylinder (axis z, from z = 0 to ``height``) as a 186, whose side is a surface
    of revolution (120 form 0: a line turned about the z axis) and whose ends are planes.

    ``frame``: 3 x 4 rows of a 124 that the 120 uses as its own transform, a definition frame of the surface
    (a mirror in y keeps the same surface as a point set). ``mirror_form`` says how a mirror frame is read
    (see ``MIRROR_FORMS``). ``placement``: 3 x 4 rows of a 124 on the solid
    itself. The edges are two full circles (100) and a seam line (110)."""
    w = Writer()
    r, h = radius, height
    vl = w.add(502, [2, r, 0.0, 0.0, r, 0.0, h], form=1)
    bottom = w.add(100, [0.0, 0.0, 0.0, r, 0.0, r, 0.0])
    top = w.add(100, [h, 0.0, 0.0, r, 0.0, r, 0.0])
    seam = w.add(110, [r, 0.0, 0.0, r, 0.0, h])
    el = w.add(504, [3, bottom, vl, 1, vl, 1, top, vl, 2, vl, 2, seam, vl, 1, vl, 2], form=1)
    axis = w.add(110, [0.0, 0.0, 0.0, 0.0, 0.0, 1.0])
    generatrix = w.add(110, [r, 0.0, 0.0, r, 0.0, h])
    frame_de = w.add(124, [x for row in frame for x in row]) if frame is not None else 0
    side = w.add(120, [axis, generatrix, 0.0, 2 * math.pi], xform=frame_de)

    def plane(z, nz):
        return w.add(190, [w.add(116, [0.0, 0.0, z]), w.add(123, [0.0, 0.0, nz]), w.add(123, [1.0, 0.0, 0.0])], form=1)

    # loops: (edge index in the list, agrees with the edge's direction), counter-clockwise about their
    # surface's natural normal
    mirrored = _mirrors(frame) and mirror_form == "flipped"
    side_loop = [(1, 1), (3, 1), (2, 0), (3, 0)]
    if mirrored:
        side_loop = [(e, 1 - a) for e, a in reversed(side_loop)]
    faces = []
    for surface, loop, outward in ((plane(0.0, -1.0), [(1, 0)], 1), (plane(h, 1.0), [(2, 1)], 1),
                                   (side, side_loop, 0 if mirrored else 1)):
        lp = w.add(508, [len(loop)] + [x for e, s in loop for x in (0, el, e, s, 0)], form=1)
        faces.append((w.add(510, [surface, 1, 1, lp], form=1), outward))
    shell = w.add(514, [3] + [x for f, o in faces for x in (f, o)], form=1)
    xform = w.add(124, [x for row in placement for x in row]) if placement is not None else 0
    solid = w.add(186, [shell, 1, 0], xform=xform)
    return w.text(**text_options), dict(solid=solid, side=side, volume=math.pi * r * r * h,
                                        area=2 * math.pi * r * h + 2 * math.pi * r * r)


def revolved_cone(radius=5.0, height=10.0, apex_first=False, frame=None, mirror_form="kept", **text_options):
    """``(text, made)``: a closed cone (base disc at z = 0, apex at z = ``height``) as a 186 whose side is a
    surface of revolution (120 form 0) of a line (110) with one end on the axis, the apex. The side face has
    one bound, the base circle, and covers the apex.

    ``apex_first``: the profile runs from the apex down to the rim, so the surface's normal points in and the
    shell uses the side face reversed. ``frame``: 3 x 4 rows of a 124 that the 120 uses as its own
    transform, read as ``mirror_form`` says (see ``MIRROR_FORMS``). ``made`` gives the solid's DE, the line's and the cone's volume and area."""
    w = Writer()
    r, h = radius, height
    vl = w.add(502, [1, r, 0.0, 0.0], form=1)
    circle = w.add(100, [0.0, 0.0, 0.0, r, 0.0, r, 0.0])
    el = w.add(504, [1, circle, vl, 1, vl, 1], form=1)
    axis = w.add(110, [0.0, 0.0, 0.0, 0.0, 0.0, 1.0])
    line = w.add(110, [0.0, 0.0, h, r, 0.0, 0.0] if apex_first else [r, 0.0, 0.0, 0.0, 0.0, h])
    frame_de = w.add(124, [x for row in frame for x in row]) if frame is not None else 0
    side = w.add(120, [axis, line, 0.0, 2 * math.pi], xform=frame_de)
    base = w.add(190, [w.add(116, [0.0, 0.0, 0.0]), w.add(123, [0.0, 0.0, -1.0]), w.add(123, [1.0, 0.0, 0.0])], form=1)
    # loops run counter-clockwise about their surface's natural normal: the base's points down, the side's
    # out, or in when the profile starts at the apex
    inward = apex_first != (_mirrors(frame) and mirror_form == "flipped")
    faces = []
    for surface, agrees in ((base, 0), (side, 0 if inward else 1)):
        lp = w.add(508, [1, 0, el, 1, agrees, 0], form=1)
        faces.append(w.add(510, [surface, 1, 1, lp], form=1))
    shell = w.add(514, [2, faces[0], 1, faces[1], 0 if inward else 1], form=1)
    solid = w.add(186, [shell, 1, 0])
    slant = math.hypot(r, h)
    return w.text(**text_options), dict(solid=solid, line=line, side=side, volume=math.pi * r * r * h / 3,
                                        area=math.pi * r * slant + math.pi * r * r)


def half_cylinder(radius=5.0, height=10.0, mirrored=False, mirror_form="kept", arc_frame=False, leave_out=(),
                  **text_options):
    """``(text, made)``: a half cylinder (y >= 0, axis z, from z = 0 to ``height``) as a 186: its side a surface
    of revolution (120) of a line turned from 0 to pi, its ends half discs, its flat side the plane y = 0.

    ``mirrored``: the whole solid mirrored in y (y <= 0), written as a consistent file does: every point,
    curve and plane mirrored, the 120 written as before under a frame (124) that mirrors in y. The mirror runs
    every loop the other way; the 120's side face is written as ``mirror_form`` says (see ``MIRROR_FORMS``).
    ``arc_frame``: the two half circles (100) are written under a frame (124) that mirrors in y, their own
    coordinates mirrored so that they are the same arcs, run the same way (as OCCT writes arcs).
    ``leave_out``: faces (``"side"``, ``"bottom"``, ``"top"``, ``"flat"``) written but not listed in the shell, so
    that the solid is open there. ``made`` gives the solid's and the 120's DE and the volume and area of the whole
    half cylinder."""
    s = -1.0 if mirrored else 1.0
    r, h = radius, height

    def at(x, y, z):
        return [x, s * y, z]

    w = Writer()
    verts = [at(r, 0, 0), at(-r, 0, 0), at(r, 0, h), at(-r, 0, h)]
    vl = w.add(502, [4] + [c for v in verts for c in v], form=1)

    arc_mirror = w.add(124, [1, 0, 0, 0, 0, -1, 0, 0, 0, 0, 1, 0], form=1) if arc_frame else 0

    def arc(z):  # through +y from (r, 0) to (-r, 0); mirrored the same points run counter-clockwise from (-r, 0)
        start, end = ((-r, 0.0), (r, 0.0)) if mirrored else ((r, 0.0), (-r, 0.0))
        if arc_frame:
            # under the frame's mirror in y, the arc counter-clockwise from (x0, -y0) to (x1, -y1) about the
            # local z is the arc clockwise in the model: write it from the end to the start
            (x0, y0), (x1, y1) = end, start
            return w.add(100, [z, 0.0, 0.0, x0, -y0, x1, -y1], xform=arc_mirror)
        return w.add(100, [z, 0.0, 0.0, *start, *end])

    curves = [arc(0.0), arc(h), w.add(110, at(r, 0, 0) + at(r, 0, h)), w.add(110, at(-r, 0, 0) + at(-r, 0, h)),
              w.add(110, at(-r, 0, 0) + at(r, 0, 0)), w.add(110, at(-r, 0, h) + at(r, 0, h))]
    ends = [(1, 2), (3, 4), (1, 3), (2, 4), (2, 1), (4, 3)]
    if mirrored:
        ends[0], ends[1] = (2, 1), (4, 3)
    el = w.add(504, [6] + [x for c, (a, b) in zip(curves, ends) for x in (c, vl, a, vl, b)], form=1)
    arc_b, arc_t, line_r, line_l, dia_b, dia_t = 1, 2, 3, 4, 5, 6
    axis = w.add(110, [0.0, 0.0, 0.0, 0.0, 0.0, 1.0])
    profile = w.add(110, [r, 0.0, 0.0, r, 0.0, h])
    frame = w.add(124, [1, 0, 0, 0, 0, -1, 0, 0, 0, 0, 1, 0]) if mirrored else 0
    side = w.add(120, [axis, profile, 0.0, math.pi], xform=frame)

    def plane(p, n):
        return w.add(190, [w.add(116, p), w.add(123, n), w.add(123, [1.0, 0.0, 0.0])], form=1)

    # the unmirrored loops: (edge, runs along the edge's direction), counter-clockwise about the outward normal
    loops = [("side", side, [(arc_b, 1), (line_l, 1), (arc_t, 0), (line_r, 0)]),
             ("bottom", plane([0.0, 0.0, 0.0], [0.0, 0.0, -1.0]), [(dia_b, 0), (arc_b, 0)]),
             ("top", plane([0.0, 0.0, h], [0.0, 0.0, 1.0]), [(arc_t, 1), (dia_t, 1)]),
             ("flat", plane([0.0, 0.0, 0.0], at(0.0, -1.0, 0.0)), [(dia_b, 1), (line_r, 1), (dia_t, 0), (line_l, 0)])]
    faces = []
    for name, surface, loop in loops:
        if mirrored:
            loop = [(e, 1 - a if e in (arc_b, arc_t) else a) for e, a in loop]
            if name != "side" or mirror_form == "kept":
                loop = [(e, 1 - a) for e, a in reversed(loop)]
        lp = w.add(508, [len(loop)] + [x for e, a in loop for x in (0, el, e, a, 0)], form=1)
        flipped = mirrored and name == "side" and mirror_form == "flipped"
        if name not in leave_out:
            faces.append((w.add(510, [surface, 1, 1, lp], form=1), 0 if flipped else 1))
    shell = w.add(514, [len(faces)] + [x for f, o in faces for x in (f, o)], form=1)
    solid = w.add(186, [shell, 1, 0])
    return w.text(**text_options), dict(solid=solid, side=side, volume=math.pi * r * r * h / 2,
                                        area=math.pi * r * h + math.pi * r * r + 2 * r * h)


def sewn_cylinder(radius=5.0, height=10.0, bottom_with_loop=False, **text_options):
    """``(text, made)``: a closed cylinder (axis z, from z = 0 to ``height``) as three trimmed surfaces (144)
    and no B-rep, as OCCT writes them: the side a surface of revolution (120) of a line, bounded by a curve on
    the surface (142) given in its parameter space (B: u along the profile, v the angle) and in model space
    (C), piece for piece (bottom circle, seam, top circle, seam back); the ends planes (108) bounded by their
    circles. Every full circle (100) is written counter-clockwise about +z, its own direction, so the side's
    bottom circle runs against the side's loop in C, which its B piece (v decreasing) gives.

    ``bottom_with_loop``: the side's bottom circle written the way the loop runs (clockwise about +z, under a
    frame turning it over, diag(1, -1, -1)), as a writer that orders C itself would. ``made`` gives the side's
    142, its bottom circle's DE and the volume and area."""
    w = Writer()
    r, h = radius, height
    tau = 2 * math.pi
    axis = w.add(110, [0.0, 0.0, 0.0, 0.0, 0.0, 1.0])
    side = w.add(120, [axis, w.add(110, [r, 0.0, 0.0, r, 0.0, h]), 0.0, tau])
    # B, counter-clockwise in (u, v): down u = 0, along v = 0, up u = 1, back along v = 2 pi
    b_pieces = [((0, tau), (0, 0)), ((0, 0), (1, 0)), ((1, 0), (1, tau)), ((1, tau), (0, tau))]
    b = w.add(102, [4] + [w.add(110, [p[0], p[1], 0.0, q[0], q[1], 0.0]) for p, q in b_pieces])

    def circle(z):
        return w.add(100, [z, 0.0, 0.0, r, 0.0, r, 0.0])

    if bottom_with_loop:
        turned = w.add(124, [1, 0, 0, 0, 0, -1, 0, 0, 0, 0, -1, 0])
        bottom = w.add(100, [0.0, 0.0, 0.0, r, 0.0, r, 0.0], xform=turned)
    else:
        bottom = circle(0.0)
    c = w.add(102, [4, bottom, w.add(110, [r, 0.0, 0.0, r, 0.0, h]), circle(h), w.add(110, [r, 0.0, h, r, 0.0, 0.0])])
    side_cos = w.add(142, [0, side, b, c, 3])
    w.add(144, [side, 1, 0, side_cos])
    for z, n in ((0.0, -1.0), (h, 1.0)):
        plane = w.add(108, [0.0, 0.0, n, n * z, 0, 0.0, 0.0, 0.0, 0.0])
        w.add(144, [plane, 1, 0, w.add(142, [0, plane, 0, circle(z), 2])])
    return w.text(**text_options), dict(cos=side_cos, bottom=bottom, volume=math.pi * r * r * h,
                                        area=2 * math.pi * r * h + 2 * math.pi * r * r)


def holed_plate(top_outer="ccw", top_hole="circle", bottom_outer="ccw", bottom_hole="arcs", radius=3.0, height=5.0,
                half=10.0, extra_ring=None, **text_options):
    """``(text, made)``: a square plate (``2 half`` square, ``height`` thick, z from 0) with a round hole of
    ``radius`` through it on the z axis, as nine trimmed surfaces (144) and no B-rep, as OCCT writes them: four
    side planes; the hole wall a surface of revolution (120) of a line, bounded by a curve on the surface (142)
    given in its parameter space (B: u along the profile, v the angle) and in model space (C), piece for piece:
    the bottom circle as two arcs met by the seam at v = 0, the seam, the top full circle, the seam back; and the
    two end plates (108), each bounded by its square and its hole in model space alone (142s with no B).

    Every loop is written in a direction of its own, as a writer that leaves directions to the reader would:
    ``*_outer`` the square counter-clockwise (``"ccw"``) or clockwise (``"cw"``) about +z; ``top_hole`` a full
    circle either way (``"circle"``, ``"circle_cw"``: under a frame turning it over, diag(1, -1, -1));
    ``bottom_hole`` two arcs (100) each counter-clockwise (``"arcs"``, the wall's own arcs), each clockwise
    (``"arcs_cw"``), or counter-clockwise arcs of their own whose second starts 1e-9 past where the first ends
    (``"arcs_noisy"``: two shared ends at rounding distances, the farther at the second arc's start).

    ``extra_ring``: one more trimmed surface, not part of the solid, as some files carry (a fill or a construction
    face): a flat ring on the bottom plate's plane, from the hole's circle out to twice its radius, each circle two
    arcs in model space alone. ``"shared"``: its inner arcs meet where the wall's do, so it shares the hole's two
    edges with the solid (each then used by three faces); ``"apart"``: its inner arcs meet a quarter turn on, so
    its edges are its own. ``made["ring"]`` gives its 144, ``made["wall"]`` and ``made["bottom"]`` the hole wall's
    and the bottom plate's.

    ``made`` gives the bottom plate's hole 142 and its two arcs, the volume and the area."""
    w = Writer()
    r, h, a = radius, height, half
    tau = 2 * math.pi
    turned = w.add(124, [1, 0, 0, 0, 0, -1, 0, 0, 0, 0, -1, 0])

    def arc(z, s, e, cw=False, rad=None):
        q = r if rad is None else rad
        if cw:
            return w.add(100, [-z, 0.0, 0.0, q * math.cos(s), -q * math.sin(s), q * math.cos(e), -q * math.sin(e)],
                         xform=turned)
        return w.add(100, [z, 0.0, 0.0, q * math.cos(s), q * math.sin(s), q * math.cos(e), q * math.sin(e)])

    axis = w.add(110, [0.0, 0.0, 0.0, 0.0, 0.0, 1.0])
    wall = w.add(120, [axis, w.add(110, [r, 0.0, 0.0, r, 0.0, h]), 0.0, tau])
    b_pieces = [((0, math.pi), (0, 0)), ((0, 0), (1, 0)), ((1, 0), (1, tau)), ((1, tau), (0, tau)),
                ((0, tau), (0, math.pi))]
    b = w.add(102, [5] + [w.add(110, [p[0], p[1], 0.0, q[0], q[1], 0.0]) for p, q in b_pieces])
    up, down = arc(0.0, 0.0, math.pi), arc(0.0, math.pi, tau)
    c = w.add(102, [5, up, w.add(110, [r, 0.0, 0.0, r, 0.0, h]), arc(h, 0.0, 0.0), w.add(110, [r, 0.0, h, r, 0.0, 0.0]),
                    down])
    made = {"wall": w.add(144, [wall, 1, 0, w.add(142, [0, wall, b, c, 3])])}
    corners = [(-a, -a), (a, -a), (a, a), (-a, a)]
    for (x0, y0), (x1, y1) in zip(corners, corners[1:] + corners[:1]):
        nx, ny = (y1 - y0) / (2 * a), -(x1 - x0) / (2 * a)
        plane = w.add(108, [nx, ny, 0.0, nx * x0 + ny * y0, 0, 0.0, 0.0, 0.0, 0.0])
        loop = w.add(102, [4, w.add(110, [x0, y0, 0.0, x1, y1, 0.0]), w.add(110, [x1, y1, 0.0, x1, y1, h]),
                           w.add(110, [x1, y1, h, x0, y0, h]), w.add(110, [x0, y0, h, x0, y0, 0.0])])
        w.add(144, [plane, 1, 0, w.add(142, [0, plane, 0, loop, 2])])

    def square(z, way):
        pts = corners if way == "ccw" else corners[::-1]
        return w.add(102, [4] + [w.add(110, [*pts[i], z, *pts[(i + 1) % 4], z]) for i in range(4)])

    def hole(z, how):
        if how in ("circle", "circle_cw"):
            return arc(z, 0.0, 0.0, cw=how == "circle_cw")
        if how == "arcs":
            pieces = [up, down]
        elif how == "arcs_cw":
            pieces = [arc(z, 0.0, math.pi, cw=True), arc(z, math.pi, tau, cw=True)]
        else:
            pieces = [arc(z, 0.0, math.pi), arc(z, math.pi + 1e-9 / r, tau)]
        made["arcs"] = pieces
        return w.add(102, [2] + pieces)

    for z, n, how, way in ((0.0, -1.0, bottom_hole, bottom_outer), (h, 1.0, top_hole, top_outer)):
        plane = w.add(108, [0.0, 0.0, n, n * z, 0, 0.0, 0.0, 0.0, 0.0])
        outer = w.add(142, [0, plane, 0, square(z, way), 2])
        inner = w.add(142, [0, plane, 0, hole(z, how), 2])
        plate = w.add(144, [plane, 1, 1, outer, inner])
        if z == 0.0:
            made["hole"], made["bottom"] = inner, plate
    if extra_ring:
        turn = 0.0 if extra_ring == "shared" else math.pi / 2
        ring = w.add(108, [0.0, 0.0, -1.0, 0.0, 0, 0.0, 0.0, 0.0, 0.0])
        outer = w.add(102, [2, arc(0.0, 0.0, math.pi, rad=2 * r), arc(0.0, math.pi, tau, rad=2 * r)])
        inner = w.add(102, [2, arc(0.0, turn, turn + math.pi), arc(0.0, turn + math.pi, turn + tau)])
        made["ring"] = w.add(144, [ring, 1, 1, w.add(142, [0, ring, 0, outer, 2]), w.add(142, [0, ring, 0, inner, 2])])
    made["volume"] = (2 * a) ** 2 * h - math.pi * r * r * h
    made["area"] = 2 * ((2 * a) ** 2 - math.pi * r * r) + 4 * (2 * a) * h + 2 * math.pi * r * h
    return w.text(**text_options), made


def d_plate(noisy=None, line_first=False, radius=12.0, offset=-5.0, hole=3.0, height=5.0, **text_options):
    """``(text, made)``: a D-shaped plate (a half disc of ``radius`` about (0, ``offset``), y >= ``offset``,
    ``height`` thick) with a round hole of radius ``hole`` on the z axis, as trimmed surfaces (144): the
    curved side a surface of revolution (120) of a line turned from 0 to pi, bounded with B and C; the flat side
    the plane y = ``offset``; the hole wall bounded as ``holed_plate``'s. Each end plate is bounded by its D in
    model space alone (a 142 with no B: the arc counter-clockwise about +z and its chord, the arc first unless
    ``line_first``) and its hole (top: a full circle; bottom: the wall's two arcs).

    The arc's end at angle pi comes out of the kernel's cosine and sine about 1e-15 off the chord's start, its
    start at angle 0 exactly on the chord's end: as written, each D is read with its arc backwards. ``noisy``
    (``"top"`` or ``"bottom"``): that plate's chord ends 1e-9 short of the arc's start, so its D comes out the
    other way from the other plate's. ``made`` gives each plate's outer 142 and pieces, the volume and area."""
    w = Writer()
    big_r, cy, r, h = radius, offset, hole, height
    tau = 2 * math.pi

    def arc(z, s, e, c=(0.0, 0.0), rad=None):
        rad = r if rad is None else rad
        return w.add(100, [z, c[0], c[1], c[0] + rad * math.cos(s), c[1] + rad * math.sin(s),
                           c[0] + rad * math.cos(e), c[1] + rad * math.sin(e)])

    axis = w.add(110, [0.0, 0.0, 0.0, 0.0, 0.0, 1.0])
    wall = w.add(120, [axis, w.add(110, [r, 0.0, 0.0, r, 0.0, h]), 0.0, tau])
    b_pieces = [((0, math.pi), (0, 0)), ((0, 0), (1, 0)), ((1, 0), (1, tau)), ((1, tau), (0, tau)),
                ((0, tau), (0, math.pi))]
    b = w.add(102, [5] + [w.add(110, [p[0], p[1], 0.0, q[0], q[1], 0.0]) for p, q in b_pieces])
    up, down = arc(0.0, 0.0, math.pi), arc(0.0, math.pi, tau)
    c = w.add(102, [5, up, w.add(110, [r, 0.0, 0.0, r, 0.0, h]), arc(h, 0.0, 0.0), w.add(110, [r, 0.0, h, r, 0.0, 0.0]),
                    down])
    w.add(144, [wall, 1, 0, w.add(142, [0, wall, b, c, 3])])
    side_axis = w.add(110, [0.0, cy, 0.0, 0.0, cy, 1.0])
    side = w.add(120, [side_axis, w.add(110, [big_r, cy, 0.0, big_r, cy, h]), 0.0, math.pi])
    b_side = [((0, math.pi), (0, 0)), ((0, 0), (1, 0)), ((1, 0), (1, math.pi)), ((1, math.pi), (0, math.pi))]
    b2 = w.add(102, [4] + [w.add(110, [p[0], p[1], 0.0, q[0], q[1], 0.0]) for p, q in b_side])
    arcs = {z: arc(z, 0.0, math.pi, (0.0, cy), big_r) for z in (0.0, h)}
    c2 = w.add(102, [4, arcs[0.0], w.add(110, [big_r, cy, 0.0, big_r, cy, h]), arcs[h],
                     w.add(110, [-big_r, cy, h, -big_r, cy, 0.0])])
    w.add(144, [side, 1, 0, w.add(142, [0, side, b2, c2, 3])])
    flat = w.add(108, [0.0, -1.0, 0.0, -cy, 0, 0.0, 0.0, 0.0, 0.0])
    loop = w.add(102, [4, w.add(110, [-big_r, cy, 0.0, big_r, cy, 0.0]), w.add(110, [big_r, cy, 0.0, big_r, cy, h]),
                       w.add(110, [big_r, cy, h, -big_r, cy, h]), w.add(110, [-big_r, cy, h, -big_r, cy, 0.0])])
    w.add(144, [flat, 1, 0, w.add(142, [0, flat, 0, loop, 2])])
    made = {}
    for z, n, which in ((0.0, -1.0, "bottom"), (h, 1.0, "top")):
        plane = w.add(108, [0.0, 0.0, n, n * z, 0, 0.0, 0.0, 0.0, 0.0])
        chord = w.add(110, [-big_r, cy, z, big_r - (1e-9 if noisy == which else 0.0), cy, z])
        pieces = [chord, arcs[z]] if line_first else [arcs[z], chord]
        outer = w.add(142, [0, plane, 0, w.add(102, [2] + pieces), 2])
        inner = w.add(142, [0, plane, 0, w.add(102, [2, up, down]) if z == 0.0 else arc(h, 0.0, 0.0), 2])
        made[which] = {"outer": outer, "pieces": pieces}
        w.add(144, [plane, 1, 1, outer, inner])
    made["volume"] = (math.pi * big_r ** 2 / 2 - math.pi * r * r) * h
    made["area"] = 2 * (math.pi * big_r ** 2 / 2 - math.pi * r * r) + math.pi * big_r * h + 2 * big_r * h + 2 * math.pi * r * h
    return w.text(**text_options), made
