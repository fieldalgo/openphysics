# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The hand-made STEP files of the stage 8 clean-up corpus (cad_cleanup_cases.json): a 10 mm cube as planar
faces, written so that each file's gaps, free edges and loops are known from its construction. Each face is a
loop of vertex numbers (outward, counterclockwise seen from outside); two faces share an edge only where they
use the same two vertex numbers, so a face given its own vertices leaves its edges and its neighbours' edges
free. Run ``python tests/simcase/cad_cleanup_steps.py`` to write the files; test_cad_cleanup_corpus.py checks
that the committed files are these bytes."""
from pathlib import Path

DATA = Path(__file__).parent / "data" / "cad_step" / "stage8"
A = 10.0
CUBE = [(0, 0, 0), (A, 0, 0), (A, A, 0), (0, A, 0), (0, 0, A), (A, 0, A), (A, A, A), (0, A, A)]
SIDES = {"x0": (0, 4, 7, 3), "x1": (1, 2, 6, 5), "y0": (0, 1, 5, 4), "y1": (3, 7, 6, 2), "z0": (0, 3, 2, 1)}
TOP = (4, 5, 6, 7)


def fmt(x):
    """A Part 21 real: Python's shortest repr, with the decimal point the format requires."""
    s = repr(float(x))
    if "e" in s or "E" in s:
        mantissa, exponent = s.split("e")
        return (mantissa if "." in mantissa else mantissa + ".") + "E" + exponent
    return s[:-1] if s.endswith(".0") else s


def newell(points):
    n = [0.0, 0.0, 0.0]
    for i, p in enumerate(points):
        q = points[(i + 1) % len(points)]
        n[0] += (p[1] - q[1]) * (p[2] + q[2])
        n[1] += (p[2] - q[2]) * (p[0] + q[0])
        n[2] += (p[0] - q[0]) * (p[1] + q[1])
    m = sum(c * c for c in n) ** 0.5
    return [c / m for c in n]


class Writer:
    def __init__(self):
        self.lines = []

    def add(self, text):
        self.lines.append(text)
        return f"#{len(self.lines)}"

    def point(self, p):
        return self.add(f"CARTESIAN_POINT('',({','.join(fmt(c) for c in p)}))")

    def direction(self, d):
        return self.add(f"DIRECTION('',({','.join(fmt(c) for c in d)}))")


def write(description, vertices, faces, surface_model=False):
    """Part 21 text of ``faces`` ({name: loop of indices into vertices}), a MANIFOLD_SOLID_BREP of a
    CLOSED_SHELL (the file declares a solid whether or not it closes) or, with ``surface_model``, a
    SHELL_BASED_SURFACE_MODEL of an OPEN_SHELL."""
    w = Writer()
    w.add("APPLICATION_CONTEXT('automotive design')")
    w.add("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#1)")
    w.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))")
    w.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))")
    w.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())")
    w.add("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#3,'distance_accuracy_value','confusion accuracy')")
    w.add("(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#6))"
          "GLOBAL_UNIT_ASSIGNED_CONTEXT((#3,#4,#5))REPRESENTATION_CONTEXT('',''))")
    w.add("PRODUCT_CONTEXT('',#1,'mechanical')")
    w.add("PRODUCT('part','part','',(#8))")
    w.add("PRODUCT_RELATED_PRODUCT_CATEGORY('part','',(#9))")
    w.add("PRODUCT_DEFINITION_FORMATION('','',#9)")
    w.add("PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design')")
    w.add("PRODUCT_DEFINITION('design','',#11,#12)")
    w.add("PRODUCT_DEFINITION_SHAPE('','',#13)")
    origin = w.add(f"AXIS2_PLACEMENT_3D('',{w.point((0, 0, 0))},{w.direction((0, 0, 1))},{w.direction((1, 0, 0))})")
    vtx = {}
    for i in sorted({i for loop in faces.values() for i in loop}):
        vtx[i] = w.add(f"VERTEX_POINT('',{w.point(vertices[i])})")
    edges = {}
    names = {}
    for name, loop in faces.items():
        oriented = []
        for k, a in enumerate(loop):
            b = loop[(k + 1) % len(loop)]
            key = (min(a, b), max(a, b))
            if key not in edges:
                p, q = vertices[key[0]], vertices[key[1]]
                d = [q[j] - p[j] for j in range(3)]
                length = sum(c * c for c in d) ** 0.5
                vector = w.add(f"VECTOR('',{w.direction([c / length for c in d])},{fmt(length)})")
                line = w.add(f"LINE('',{w.point(p)},{vector})")
                edges[key] = w.add(f"EDGE_CURVE('',{vtx[key[0]]},{vtx[key[1]]},{line},.T.)")
            oriented.append(w.add(f"ORIENTED_EDGE('',*,*,{edges[key]},{'.T.' if a == key[0] else '.F.'})"))
        loop_ref = w.add(f"EDGE_LOOP('',({','.join(oriented)}))")
        bound = w.add(f"FACE_OUTER_BOUND('',{loop_ref},.T.)")
        pts = [vertices[i] for i in loop]
        n = newell(pts)
        e = [pts[1][j] - pts[0][j] for j in range(3)]
        m = sum(c * c for c in e) ** 0.5
        place = w.add(f"AXIS2_PLACEMENT_3D('',{w.point(pts[0])},{w.direction(n)},{w.direction([c / m for c in e])})")
        plane = w.add(f"PLANE('',{place})")
        names[name] = w.add(f"ADVANCED_FACE('{name}',({bound}),{plane},.T.)")
    face_list = ",".join(names.values())
    if surface_model:
        shell = w.add(f"OPEN_SHELL('',({face_list}))")
        item = w.add(f"SHELL_BASED_SURFACE_MODEL('faces',({shell}))")
        rep = w.add(f"MANIFOLD_SURFACE_SHAPE_REPRESENTATION('part',({origin},{item}),#7)")
    else:
        shell = w.add(f"CLOSED_SHELL('',({face_list}))")
        item = w.add(f"MANIFOLD_SOLID_BREP('box',{shell})")
        rep = w.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('part',({origin},{item}),#7)")
    w.add(f"SHAPE_DEFINITION_REPRESENTATION(#14,{rep})")
    head = ["ISO-10303-21;", "HEADER;", f"FILE_DESCRIPTION(('{description}'),'2;1');",
            "FILE_NAME('acceptance','2026-12-22T00:00:00',(''),(''),'','','');",
            "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));", "ENDSEC;", "DATA;"]
    body = [f"#{i + 1}={line};" for i, line in enumerate(w.lines)]
    face_numbers = {name: int(ref[1:]) for name, ref in names.items()}
    return "\n".join(head + body + ["ENDSEC;", "END-ISO-10303-21;", ""]), face_numbers


def top_lifted(z_of):
    """The cube with its top face on its own four vertices 8..11 at heights z_of(x, y): every side's top edge
    and every top-face edge is free."""
    vertices = CUBE + [(x, y, round(z_of(x, y), 12)) for x, y, _ in CUBE[4:]]
    return vertices, {**SIDES, "z1": (8, 9, 10, 11)}


def files():
    """{file name: (description, text, face entity numbers by face name)}."""
    out = {}
    specs = {
        "s8_box_closed.step": ("cube 10 mm, closed", CUBE, {**SIDES, "z1": TOP}, False),
        "s8_box_shift_0p01.step": ("cube 10 mm, top face lifted 0.01 mm", *top_lifted(lambda x, y: A + 0.01), False),
        "s8_box_shift_0p5.step": ("cube 10 mm, top face lifted 0.5 mm", *top_lifted(lambda x, y: A + 0.5), False),
        "s8_box_tilt.step": ("cube 10 mm, top face at 10.02 + 0.003 y mm",
                             *top_lifted(lambda x, y: A + 0.02 + 0.003 * y), False),
        "s8_box_open_top.step": ("cube 10 mm, top face missing", CUBE, dict(SIDES), False),
        "s8_box_surface.step": ("cube 10 mm without its top, as a surface model", CUBE, dict(SIDES), True),
        "s8_box_shift_0p2.step": ("cube 10 mm, top face lifted 0.2 mm", *top_lifted(lambda x, y: A + 0.2), False),
        "s8_box_shift_0p3.step": ("cube 10 mm, top face lifted 0.3 mm", *top_lifted(lambda x, y: A + 0.3), False),
        "s8_square_open_solid.step": ("one 10 mm square declared as a solid", CUBE, {"z0": (0, 1, 2, 3)}, False),
        "s8_square_surface.step": ("one 10 mm square as a surface model", CUBE, {"z0": (0, 1, 2, 3)}, True),
    }
    for name, (description, vertices, faces, surface) in specs.items():
        text, numbers = write(description, vertices, faces, surface)
        out[name] = (description, text, numbers)
    return out


if __name__ == "__main__":
    DATA.mkdir(parents=True, exist_ok=True)
    for name, (_, text, numbers) in files().items():
        (DATA / name).write_text(text, encoding="utf-8", newline="\n")
        print(name, numbers)
