# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A STEP file of a board with n x n packages standing on it, and the document that imports every solid.

The board is 10 n x 10 n x 2 mm; each package a box 6 x 6 x 5 mm on its top face, 2 mm inside a 10 mm cell of its own,
so that no two packages touch and every contact is 36 mm2. With ``spline`` the packages are pillars instead, whose
outline is four cubic arcs (B-spline edges and faces) that no circle or ellipse fits."""
import hashlib
import re

from cad_cleanup_steps import SIDES, TOP, Writer, write

CELL, SIDE, THICK, TALL = 10.0, 6.0, 2.0, 5.0
PILLAR_AREA = 22.3476  # mm2, exactly: (x dy - y dx) / 2 integrated along the pillar's four cubic arcs
SHARED = 17  # the entities write() puts before a solid's own: contexts, units, the product and the origin's frame


def box(low, high):
    """The Part 21 lines of one box as a solid, numbered from 1 with the shared entities first."""
    (a, b, c), (d, e, f) = low, high
    corners = [(a, b, c), (d, b, c), (d, e, c), (a, e, c), (a, b, f), (d, b, f), (d, e, f), (a, e, f)]
    return write("a board with packages", corners, {**SIDES, "z1": TOP})[0].splitlines()


def pillar(x, y):
    """The lines, as ``box`` gives them, of a pillar on the board about the axis through (x, y)."""
    lines = box((0, 0, 0), (1, 1, 1))
    start = lines.index("DATA;") + 1
    w = Writer()
    w.lines = [line.split("=", 1)[1][:-1] for line in lines[start:start + SHARED]]
    a, b, k = 3.0, 2.2, 0.7
    ends = [(a, 0), (0, b), (-a, 0), (0, -b)]
    inner = [((a, k * b), (k * a, b)), ((-k * a, b), (-a, k * b)), ((-a, -k * b), (-k * a, -b)), ((k * a, -b), (a, -k * b))]

    def at(p, level):
        return w.point((x + p[0], y + p[1], THICK + level * TALL))

    def used(edge, forward):
        return w.add(f"ORIENTED_EDGE('',*,*,{edge},{'.T.' if forward else '.F.'})")

    def face(edges, surface):
        loop = w.add(f"EDGE_LOOP('',({','.join(edges)}))")
        bound = w.add(f"FACE_OUTER_BOUND('',{loop},.T.)")
        return w.add(f"ADVANCED_FACE('',({bound}),{surface},.T.)")

    corner = [[w.add(f"VERTEX_POINT('',{at(p, level)})") for p in ends] for level in (0, 1)]
    poles = [[[at(p, level) for p in (ends[i], *inner[i], ends[(i + 1) % 4])] for i in range(4)] for level in (0, 1)]
    arcs = [[w.add(f"EDGE_CURVE('',{corner[level][i]},{corner[level][(i + 1) % 4]},"
                   + w.add(f"B_SPLINE_CURVE_WITH_KNOTS('',3,({','.join(poles[level][i])}),.UNSPECIFIED.,.F.,.F.,(4,4),"
                           "(0.,1.),.UNSPECIFIED.)") + ",.T.)") for i in range(4)] for level in (0, 1)]
    up = []
    for i in range(4):
        vector = w.add(f"VECTOR('',{w.direction((0, 0, 1))},1.)")
        line = w.add(f"LINE('',{at(ends[i], 0)},{vector})")
        up.append(w.add(f"EDGE_CURVE('',{corner[0][i]},{corner[1][i]},{line},.T.)"))
    faces = []
    for level, edges in ((0, [used(e, False) for e in reversed(arcs[0])]), (1, [used(e, True) for e in arcs[1]])):
        frame = w.add(f"AXIS2_PLACEMENT_3D('',{at((0, 0), level)},{w.direction((0, 0, 2 * level - 1))},{w.direction((1, 0, 0))})")
        faces.append(face(edges, w.add(f"PLANE('',{frame})")))
    for i in range(4):
        net = ",".join(f"({low},{high})" for low, high in zip(poles[0][i], poles[1][i]))
        side = w.add(f"B_SPLINE_SURFACE_WITH_KNOTS('',3,1,({net}),.UNSPECIFIED.,.F.,.F.,.F.,(4,4),(2,2),(0.,1.),(0.,1.),"
                     ".UNSPECIFIED.)")
        edges = [used(arcs[0][i], True), used(up[(i + 1) % 4], True), used(arcs[1][i], False), used(up[i], False)]
        faces.append(face(edges, side))
    shell = w.add(f"CLOSED_SHELL('',({','.join(faces)}))")
    w.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('part',(#{SHARED},{w.add(f'MANIFOLD_SOLID_BREP({chr(39) * 2},{shell})')}),#7)")
    return lines[:start] + [f"#{i + 1}={line};" for i, line in enumerate(w.lines)]


def joined(files):
    """One file's text with the solid of each of ``files`` (lines as ``box`` gives them), and the solids' entity numbers."""
    start = files[0].index("DATA;") + 1
    out, solids, representation = files[0][:start + SHARED], [], ""
    for lines in files:
        moved = len(out) - start - SHARED
        for line in lines[start + SHARED:]:
            line = re.sub(r"#(\d+)", lambda k: f"#{int(k[1]) + moved * (int(k[1]) > SHARED)}", line)
            if "ADVANCED_BREP_SHAPE_REPRESENTATION" in line:
                representation = representation or line
                break
            out.append(line)
        solids.append(len(out) - start)
        assert out[-1].startswith(f"#{solids[-1]}=MANIFOLD_SOLID_BREP"), out[-1]
    k = len(out) - start + 1
    items = ",".join(f"#{s}" for s in solids)
    out.append(re.sub(r"^#\d+=(.*\(#\d+,)#\d+\)", rf"#{k}=\g<1>{items})", representation))
    out.append(f"#{k + 1}=SHAPE_DEFINITION_REPRESENTATION(#14,#{k});")
    return "\n".join([*out, "ENDSEC;", "END-ISO-10303-21;", ""]), solids


def board(n, spline=False):
    """The file's text and the entity number of each solid, the board's first, then the packages' row by row."""
    m = (CELL - SIDE) / 2
    lows = [(CELL * (i % n) + m, CELL * (i // n) + m) for i in range(n * n)]
    files = [box((0, 0, 0), (CELL * n, CELL * n, THICK))]
    files += [pillar(x + SIDE / 2, y + SIDE / 2) if spline else box((x, y, THICK), (x + SIDE, y + SIDE, THICK + TALL))
              for x, y in lows]
    return joined(files)


def document(n, spline=False):
    """The version 16 document that imports the board (body3) and every package (body13, body23, ...)."""
    text, solids = board(n, spline)
    file = {"id": "file1", "name": "board.step", "sha256": hashlib.sha256(text.encode()).hexdigest(),
            "bytes": len(text.encode()), "text": text}
    commands = [{"op": "import", "id": f"import{10 * k + 2}", "file": "file1", "body": f"body{10 * k + 3}", "item": s,
                 "occurrence": [0]} for k, s in enumerate(solids)]
    return {"format": "openphysics-cad", "version": 16, "name": "board", "unit": "mm", "next_id": 10 * len(solids) + 3,
            "workplanes": [], "commands": commands, "materials": [], "bodies": [], "interfaces": [], "conditions": [],
            "studies": [], "files": [file]}
