# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the hand-made STEP files of the CAD stage 5 acceptance corpus.

Each file is written from the public ISO 10303-21 and AP214 structure by this script alone, with
boxes whose measures are exact: a millimetre box, an inch box, one part holding two solids, an
assembly placing one box part twice, a box whose closed shell misses a face, a file without a solid,
a file that is not STEP, a file with a byte that is not UTF-8, one with a control character, and a
box with one vertex 0.0005 mm off its edges and one 0.00005 mm off, and a grooved cylinder whose outer wall is one face in two
bands. The corpus records each file's
SHA-256; ``python studies/cad_part_step_fixtures.py --check`` writes nothing and fails when a file
differs from what this script makes.

    python studies/cad_part_step_fixtures.py [--check]
"""
import argparse
import hashlib
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "tests" / "simcase" / "data" / "cad_step"


def real(x):
    """A Part 21 real: shortest round-trip text with a decimal point."""
    t = repr(float(x))
    if "e" in t:
        m, e = t.split("e")
        return (m if "." in m else m + ".") + "E" + e
    return t if "." in t else t + "."


class Writer:
    def __init__(self):
        self.lines, self.n = [], 0

    def add(self, text):
        self.n += 1
        self.lines.append(f"#{self.n}={text};")
        return f"#{self.n}"

    def point(self, p):
        return self.add(f"CARTESIAN_POINT('',({','.join(real(c) for c in p)}))")

    def direction(self, d):
        return self.add(f"DIRECTION('',({','.join(real(c) for c in d)}))")

    def axis(self, origin=(0, 0, 0), z=(0, 0, 1), x=(1, 0, 0)):
        return self.add(f"AXIS2_PLACEMENT_3D('',{self.point(origin)},{self.direction(z)},{self.direction(x)})")

    def context(self, inch=False):
        mm = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))")
        length = mm
        if inch:
            measure = self.add(f"LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),{mm})")
            dims = self.add("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)")
            length = self.add(f"(CONVERSION_BASED_UNIT('INCH',{measure})LENGTH_UNIT()NAMED_UNIT({dims}))")
        rad = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))")
        sr = self.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())")
        unc = self.add(f"UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({real(1e-7 if not inch else 4e-9)}),{length},"
                       "'distance_accuracy_value','confusion accuracy')")
        return self.add("(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((" + unc + "))"
                        f"GLOBAL_UNIT_ASSIGNED_CONTEXT(({length},{rad},{sr}))REPRESENTATION_CONTEXT('',''))")

    def box(self, lo, size, name="", skip_face=None, vertex_shift=None):
        """A box solid [lo, lo + size] as a MANIFOLD_SOLID_BREP of six planar ADVANCED_FACEs, faces outward."""
        x0, y0, z0 = lo
        dx, dy, dz = size
        corner = {}
        for i in (0, 1):
            for j in (0, 1):
                for k in (0, 1):
                    p = [x0 + i * dx, y0 + j * dy, z0 + k * dz]
                    if vertex_shift and vertex_shift[0] == (i, j, k):
                        p = [c + d for c, d in zip(p, vertex_shift[1])]
                    corner[i, j, k] = self.add(f"VERTEX_POINT('',{self.point(p)})")
        edges = {}

        def edge(a, b):
            key = (a, b) if a < b else (b, a)
            if key not in edges:
                pa = [(x0, y0, z0)[m] + key[0][m] * size[m] for m in range(3)]
                pb = [(x0, y0, z0)[m] + key[1][m] * size[m] for m in range(3)]
                d = [pb[m] - pa[m] for m in range(3)]
                length = max(abs(c) for c in d)
                line = self.add(f"LINE('',{self.point(pa)},{self.add(f'VECTOR({chr(39)}{chr(39)},{self.direction([c / length for c in d])},{real(length)})')})")
                edges[key] = self.add(f"EDGE_CURVE('',{corner[key[0]]},{corner[key[1]]},{line},.T.)")
            return edges[key], (a, b) == ((a, b) if a < b else (b, a))

        faces = []
        # each face: fixed axis, value, loop of corners counter-clockwise seen from outside
        specs = [
            ("x0", 0, 0, (-1, 0, 0), [(0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 0)]),
            ("x1", 0, 1, (1, 0, 0), [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)]),
            ("y0", 1, 0, (0, -1, 0), [(0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)]),
            ("y1", 1, 1, (0, 1, 0), [(0, 1, 0), (0, 1, 1), (1, 1, 1), (1, 1, 0)]),
            ("z0", 2, 0, (0, 0, -1), [(0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)]),
            ("z1", 2, 1, (0, 0, 1), [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]),
        ]
        for label, axis_index, side, normal, loop in specs:
            if label == skip_face:
                continue
            oriented = []
            for a, b in zip(loop, loop[1:] + loop[:1]):
                curve, forward = edge(a, b)
                oriented.append(self.add(f"ORIENTED_EDGE('',*,*,{curve},{'.T.' if forward else '.F.'})"))
            bound = self.add(f"FACE_OUTER_BOUND('',{self.add(f'EDGE_LOOP({chr(39)}{chr(39)},({chr(44).join(oriented)}))')},.T.)")
            origin = [(x0, y0, z0)[m] + loop[0][m] * size[m] for m in range(3)]
            ref = (0, 1, 0) if axis_index == 0 else (1, 0, 0)
            plane = self.add(f"PLANE('',{self.axis(origin, normal, ref)})")
            faces.append(self.add(f"ADVANCED_FACE('{label}',({bound}),{plane},.T.)"))
        shell = self.add(f"CLOSED_SHELL('',({','.join(faces)}))")
        return self.add(f"MANIFOLD_SOLID_BREP('{name}',{shell})")

    def product(self, name, app):
        context = self.add(f"PRODUCT_CONTEXT('',{app},'mechanical')")
        product = self.add(f"PRODUCT('{name}','{name}','',({context}))")
        self.add(f"PRODUCT_RELATED_PRODUCT_CATEGORY('part','',({product}))")
        formation = self.add(f"PRODUCT_DEFINITION_FORMATION('','',{product})")
        definition_context = self.add(f"PRODUCT_DEFINITION_CONTEXT('part definition',{app},'design')")
        return self.add(f"PRODUCT_DEFINITION('design','',{formation},{definition_context})")

    def application(self):
        app = self.add("APPLICATION_CONTEXT('automotive design')")
        self.add(f"APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,{app})")
        return app

    def text(self, description, raw_name="acceptance"):
        header = ("ISO-10303-21;\nHEADER;\n"
                  f"FILE_DESCRIPTION(('{description}'),'2;1');\n"
                  f"FILE_NAME('{raw_name}','2026-12-10T00:00:00',(''),(''),'','','');\n"
                  "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n")
        return header + "\n".join(self.lines) + "\nENDSEC;\nEND-ISO-10303-21;\n"


def part_file(solids, description, inch=False, name="part"):
    """One part whose ADVANCED_BREP_SHAPE_REPRESENTATION holds the given solids [(lo, size, name)]."""
    w = Writer()
    app = w.application()
    ctx = w.context(inch)
    definition = w.product(name, app)
    shape = w.add(f"PRODUCT_DEFINITION_SHAPE('','',{definition})")
    items = [w.axis()] + [w.box(lo, size, solid_name) for lo, size, solid_name in solids]
    rep = w.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('{name}',({','.join(items)}),{ctx})")
    w.add(f"SHAPE_DEFINITION_REPRESENTATION({shape},{rep})")
    return w.text(description)


def assembly_file():
    """An assembly that places one 20 x 10 x 5 mm box part twice: 'left' moved by (30, 0, 0), and 'right'
    turned 90 degrees about z and moved by (0, 50, 10)."""
    w = Writer()
    app = w.application()
    ctx = w.context()
    part = w.product("box", app)
    part_shape = w.add(f"PRODUCT_DEFINITION_SHAPE('','',{part})")
    part_origin = w.axis()
    part_rep = w.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('box',({part_origin},{w.box((0, 0, 0), (20, 10, 5), 'box')}),{ctx})")
    w.add(f"SHAPE_DEFINITION_REPRESENTATION({part_shape},{part_rep})")
    assembly = w.product("pair", app)
    assembly_shape = w.add(f"PRODUCT_DEFINITION_SHAPE('','',{assembly})")
    placements = {"left": w.axis((30, 0, 0)), "right": w.axis((0, 50, 10), (0, 0, 1), (0, 1, 0))}
    assembly_rep = w.add(f"SHAPE_REPRESENTATION('pair',({w.axis()},{placements['left']},{placements['right']}),{ctx})")
    w.add(f"SHAPE_DEFINITION_REPRESENTATION({assembly_shape},{assembly_rep})")
    for label in ("left", "right"):
        usage = w.add(f"NEXT_ASSEMBLY_USAGE_OCCURRENCE('{label}','{label}','',{assembly},{part},$)")
        usage_shape = w.add(f"PRODUCT_DEFINITION_SHAPE('','',{usage})")
        transform = w.add(f"ITEM_DEFINED_TRANSFORMATION('','',{part_origin},{placements[label]})")
        relation = w.add(f"(REPRESENTATION_RELATIONSHIP('','',{part_rep},{assembly_rep})"
                         f"REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION({transform})SHAPE_REPRESENTATION_RELATIONSHIP())")
        w.add(f"CONTEXT_DEPENDENT_SHAPE_REPRESENTATION({relation},{usage_shape})")
    return w.text("box part placed twice")


def empty_file():
    w = Writer()
    app = w.application()
    ctx = w.context()
    definition = w.product("nothing", app)
    shape = w.add(f"PRODUCT_DEFINITION_SHAPE('','',{definition})")
    rep = w.add(f"SHAPE_REPRESENTATION('nothing',({w.axis()}),{ctx})")
    w.add(f"SHAPE_DEFINITION_REPRESENTATION({shape},{rep})")
    return w.text("a part without a solid")


def _shifted_vertex(shift=0.0005):
    """A 20 x 10 x 5 mm box whose vertex at (20, 10, 5) lies ``shift`` mm off its three edges (in x), inside
    the 0.001 mm gap that the worker's repair closes; the lines and planes are exact."""
    w = Writer()
    app = w.application()
    ctx = w.context()
    definition = w.product("box", app)
    shape = w.add(f"PRODUCT_DEFINITION_SHAPE('','',{definition})")
    solid = w.box((0, 0, 0), (20, 10, 5), "box", vertex_shift=((1, 1, 1), (shift, 0, 0)))
    rep = w.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('box',({w.axis()},{solid}),{ctx})")
    w.add(f"SHAPE_DEFINITION_REPRESENTATION({shape},{rep})")
    return w.text(f"box with one vertex {shift} mm off its edges")


def _grooved():
    """A cylinder r = 5 mm, z 0-10, with a ring groove r 3-5, z 4-6, whose outer wall is written as ONE
    ADVANCED_FACE on the cylinder r = 5 with four circular bounds (z = 0, 4, 6, 10): a face on a periodic
    surface in two bands, which the reader splits into one face per band (contract section 5, a group).
    Every circle is one closed edge with one vertex; faces point outward; each circle is used by its two
    faces in opposite senses (counter-clockwise about +z is .T.)."""
    w = Writer()
    app = w.application()
    ctx = w.context()
    definition = w.product("grooved", app)
    shape = w.add(f"PRODUCT_DEFINITION_SHAPE('','',{definition})")
    origin = w.axis()
    circle = {}
    for key, (r, z) in {"o0": (5, 0), "o4": (5, 4), "o6": (5, 6), "o10": (5, 10), "i4": (3, 4), "i6": (3, 6)}.items():
        vertex = w.add(f"VERTEX_POINT('',{w.point((r, 0, z))})")
        curve = w.add(f"CIRCLE('',{w.axis((0, 0, z))},{real(r)})")
        circle[key] = w.add(f"EDGE_CURVE('',{vertex},{vertex},{curve},.T.)")

    def bound(key, sense, outer):
        edge = w.add(f"ORIENTED_EDGE('',*,*,{circle[key]},{'.T.' if sense else '.F.'})")
        loop = w.add(f"EDGE_LOOP('',({edge}))")
        return w.add(f"{'FACE_OUTER_BOUND' if outer else 'FACE_BOUND'}('',{loop},.T.)")

    def plane(z, up):
        return w.add(f"PLANE('',{w.axis((0, 0, z), (0, 0, 1 if up else -1), (1, 0, 0))})")

    def cylinder(r):
        return w.add(f"CYLINDRICAL_SURFACE('',{w.axis()},{real(r)})")

    faces = [
        w.add(f"ADVANCED_FACE('bottom',({bound('o0', False, True)}),{plane(0, False)},.T.)"),
        w.add(f"ADVANCED_FACE('top',({bound('o10', True, True)}),{plane(10, True)},.T.)"),
        w.add(f"ADVANCED_FACE('wall',({bound('o0', True, True)},{bound('o4', False, False)},{bound('o6', True, False)},"
              f"{bound('o10', False, False)}),{cylinder(5)},.T.)"),
        w.add(f"ADVANCED_FACE('floor',({bound('o4', True, True)},{bound('i4', False, False)}),{plane(4, True)},.T.)"),
        w.add(f"ADVANCED_FACE('ceiling',({bound('o6', False, True)},{bound('i6', True, False)}),{plane(6, False)},.T.)"),
        w.add(f"ADVANCED_FACE('core',({bound('i4', True, True)},{bound('i6', False, False)}),{cylinder(3)},.T.)"),
    ]
    solid = w.add(f"MANIFOLD_SOLID_BREP('grooved',{w.add(f'CLOSED_SHELL({chr(39)}{chr(39)},({chr(44).join(faces)}))')})")
    rep = w.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('grooved',({origin},{solid}),{ctx})")
    w.add(f"SHAPE_DEFINITION_REPRESENTATION({shape},{rep})")
    return w.text("cylinder with a ring groove, its outer wall one face in two bands")


def files():
    box = part_file([((0, 0, 0), (20, 10, 5), "box")], "box 20 x 10 x 5 mm")
    out = {
        "box_mm.step": box,
        "box_inch.step": part_file([((0, 0, 0), (2, 1, 0.5), "box")], "box 2 x 1 x 0.5 in", inch=True),
        "two_solids.step": part_file([((0, 0, 0), (20, 10, 5), "large"), ((40, 0, 0), (8, 8, 8), "small")],
                                     "two solids in one part"),
        "assembly_pair.step": assembly_file(),
        "box_missing_face.step": _missing_face(),
        "no_solid.step": empty_file(),
        "not_step.step": "ISO-10303-21;\nHEADER;\nthis line is not Part 21\nENDSEC;\n",
    }
    # a box file whose description holds one ISO 8859-1 byte (0xE9), which is not UTF-8
    out["latin1.step"] = box.replace("box 20 x 10 x 5 mm", "pi\udce8ce")
    # a box file whose description holds a control character (U+0001), valid UTF-8 but refused
    out["control_char.step"] = box.replace("box 20 x 10 x 5 mm", "box\x01")
    out["box_vertex_off.step"] = _shifted_vertex()
    out["box_vertex_off_small.step"] = _shifted_vertex(0.00005)
    out["grooved_two_bands.step"] = _grooved()
    return out


def _missing_face():
    w = Writer()
    app = w.application()
    ctx = w.context()
    definition = w.product("box", app)
    shape = w.add(f"PRODUCT_DEFINITION_SHAPE('','',{definition})")
    rep = w.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('box',({w.axis()},{w.box((0, 0, 0), (20, 10, 5), 'box', skip_face='z1')}),{ctx})")
    w.add(f"SHAPE_DEFINITION_REPRESENTATION({shape},{rep})")
    return w.text("box without its top face")


def encode(text):
    return text.encode("utf-8", "surrogateescape")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    bad = []
    for name, text in files().items():
        data, path = encode(text), OUT / name
        if args.check:
            if not path.exists() or path.read_bytes() != data:
                bad.append(name)
        else:
            OUT.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
        print(f"{name} {len(data)} {hashlib.sha256(data).hexdigest()}")
    if bad:
        raise SystemExit(f"differs from the generator: {', '.join(bad)}")


if __name__ == "__main__":
    main()
