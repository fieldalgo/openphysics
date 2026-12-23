# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the hand-made STEP assemblies of the CAD stage 10 acceptance cases IA1-IA7, IA11 and IA13-IA16.

Each file is a tree of products whose own solids are exact boxes, placed in their parents by AXIS2_PLACEMENT_3D
pairs (ITEM_DEFINED_TRANSFORMATION) as the stage 5 assembly fixture places its box, written by this script and
``cad_part_step_fixtures.Writer`` alone. The expected composed placements are worked out here from the same
construction by explicit 3 x 3 matrices, not by any reader, and written to ``cad_assembly_step_expected.json``
beside the files, with each file's SHA-256. ``--check`` writes nothing and fails when a file differs.

    python studies/cad_assembly_step_fixtures.py [--check]
"""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cad_part_step_fixtures import OUT, Writer, encode, real

EXPECTED = OUT / "cad_assembly_step_expected.json"


class Node:
    """A product: its own boxes [(lo, size)] and its children, each (usage name, Node, origin, z, x) placed by an
    AXIS2_PLACEMENT_3D pair, or (usage name, Node, operator) placed by a CARTESIAN_TRANSFORMATION_OPERATOR_3D with
    ``operator`` = {"axis1", "axis2" (None for $), "axis3", "origin", "scale"}."""

    def __init__(self, name, boxes=(), children=(), colour=None):
        self.name, self.boxes, self.children, self.colour = name, list(boxes), list(children), colour


def frame(origin=(0, 0, 0), z=(0, 0, 1), x=(1, 0, 0)):
    """The rigid transform of an AXIS2_PLACEMENT_3D as (R, t): columns x, z × x, z (ISO 10303-42 build_axes)."""
    zn = _unit(z)
    xn = _unit([a - _dot(x, zn) * b for a, b in zip(x, zn)])
    y = _cross(zn, xn)
    return [[xn[i], y[i], zn[i]] for i in range(3)], list(origin)


def operator_frame(op):
    """ISO 10303-42 base_axis(3, axis1, axis2, axis3) scaled, as the geometry schema's first_proj_axis and
    second_proj_axis define it: u3 = axis3, u1 = axis1 less its u3 part, u2 = axis2 less its u3 and u1 parts, a
    missing axis2 taken as (0, 1, 0) (so a left-handed set stays left-handed either way)."""
    u3 = _unit(op["axis3"])
    a1 = op["axis1"]
    u1 = _unit([a - _dot(a1, u3) * b for a, b in zip(a1, u3)])
    a2 = (0, 1, 0) if op.get("axis2") is None else op["axis2"]
    u2 = _unit([a - _dot(a2, u3) * b - _dot(a2, u1) * c for a, b, c in zip(a2, u3, u1)])
    k = op.get("scale", 1.0)
    return [[k * u1[i], k * u2[i], k * u3[i]] for i in range(3)], list(op.get("origin", (0, 0, 0)))


def placement_of(spec):
    return operator_frame(spec[0]) if len(spec) == 1 else frame(*spec)


def _dot(a, b):
    return sum(p * q for p, q in zip(a, b))


def _cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def _unit(v):
    n = math.sqrt(_dot(v, v))
    return [c / n for c in v]


def compose(outer, inner):
    (ra, ta), (rb, tb) = outer, inner
    r = [[sum(ra[i][k] * rb[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    t = [ta[i] + sum(ra[i][k] * tb[k] for k in range(3)) for i in range(3)]
    return r, t


def assembly(root, description, inch=False):
    """The Part 21 text of the tree under ``root``, and the expected listing: every product holding boxes once,
    every occurrence of one (depth first, child order) with its path and composed transform."""
    w = Writer()
    app = w.application()
    ctx = w.context(inch)
    unit = 25.4 if inch else 1.0
    written = {}

    def write(node):
        if id(node) in written:
            return written[id(node)]
        definition = w.product(node.name, app)
        shape = w.add(f"PRODUCT_DEFINITION_SHAPE('','',{definition})")
        origin = w.axis()
        places = [w.axis(*spec) if len(spec) == 3 else None for _, _, *spec in node.children]
        rep = w.add(f"SHAPE_REPRESENTATION('{node.name}',({','.join([origin, *[p for p in places if p]])}),{ctx})")
        w.add(f"SHAPE_DEFINITION_REPRESENTATION({shape},{rep})")
        if node.boxes:
            solids = [w.box(lo, size, node.name) for lo, size in node.boxes]
            brep = w.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('{node.name}',({','.join([w.axis(), *solids])}),{ctx})")
            w.add(f"SHAPE_REPRESENTATION_RELATIONSHIP('','',{rep},{brep})")
            if node.colour:
                _colour(w, ctx, solids, node.colour)
        written[id(node)] = (definition, rep, origin)
        for (label, child, *spec), place in zip(node.children, places):
            child_definition, child_rep, child_origin = write(child)
            usage = w.add(f"NEXT_ASSEMBLY_USAGE_OCCURRENCE('{label}','{label}','',{definition},{child_definition},$)")
            usage_shape = w.add(f"PRODUCT_DEFINITION_SHAPE('','',{usage})")
            if place:
                transform = w.add(f"ITEM_DEFINED_TRANSFORMATION('','',{child_origin},{place})")
            else:
                op = spec[0]
                axis2 = w.direction(op["axis2"]) if op.get("axis2") is not None else "$"
                transform = w.add(f"CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',{w.direction(op['axis1'])},{axis2},"
                                  f"{w.point(op.get('origin', (0, 0, 0)))},{real(op.get('scale', 1.0))},"
                                  f"{w.direction(op['axis3'])})")
            relation = w.add(f"(REPRESENTATION_RELATIONSHIP('','',{child_rep},{rep})"
                             f"REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION({transform})"
                             "SHAPE_REPRESENTATION_RELATIONSHIP())")
            w.add(f"CONTEXT_DEPENDENT_SHAPE_REPRESENTATION({relation},{usage_shape})")
        return written[id(node)]

    write(root)
    products, occurrences = [], []

    def walk(node, path, placed, names):
        if node.boxes:
            if node.name not in [p["name"] for p in products]:
                products.append({"name": node.name, "boxes": len(node.boxes)})
            r, t = placed
            occurrences.append({"path": path, "product": node.name, "root": len(path) == 1, "usage": names[-1],
                                "rotation_matrix": r, "translation_mm": [unit * c for c in t],
                                "column_lengths": [math.sqrt(sum(r[i][j] ** 2 for i in range(3))) for j in range(3)],
                                "determinant": _dot(_cross([row[0] for row in r], [row[1] for row in r]),
                                                    [row[2] for row in r]),
                                "placed_boxes_mm": [[unit * c for c in _placed_box(placed, lo, size)]
                                                    for lo, size in node.boxes]})
        for k, (label, child, *spec) in enumerate(node.children):
            walk(child, [*path, k], compose(placed, placement_of(spec)), [*names, label])

    walk(root, [0], frame(), [root.name])
    return w.text(description), {"products": products, "occurrences": occurrences}


def _placed_box(placed, lo, size):
    r, t = placed
    corners = [[lo[m] + (i, j, k)[m] * size[m] for m in range(3)] for i in (0, 1) for j in (0, 1) for k in (0, 1)]
    moved = [[t[a] + sum(r[a][b] * c[b] for b in range(3)) for a in range(3)] for c in corners]
    return [min(c[a] for c in moved) for a in range(3)] + [max(c[a] for c in moved) for a in range(3)]


def _colour(w, ctx, solids, rgb):
    colour = w.add(f"COLOUR_RGB('',{','.join(repr(float(c)) for c in rgb)})")
    fill = w.add(f"FILL_AREA_STYLE('',(FILL_AREA_STYLE_COLOUR('',{colour})))")
    side = w.add(f"SURFACE_SIDE_STYLE('',(SURFACE_STYLE_FILL_AREA({fill})))")
    style = w.add(f"PRESENTATION_STYLE_ASSIGNMENT((SURFACE_STYLE_USAGE(.BOTH.,{side})))")
    items = [w.add(f"STYLED_ITEM('',({style}),{s})") for s in solids]
    w.add(f"MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',({','.join(items)}),{ctx})")


def ia1():
    """Two levels: the root places a sub-assembly turned 90 degrees about x and moved by (60, 0, 0), which places
    part 'pin' twice (at (0, 0, 0) and (0, 25, 0)); beside it, the root places part 'block' at (0, 0, 40)."""
    pin = Node("pin", [((0, 0, 0), (4, 6, 12))])
    block = Node("block", [((0, 0, 0), (30, 20, 10))])
    sub = Node("pin-pair", children=[("pin_a", pin, (0, 0, 0), (0, 0, 1), (1, 0, 0)),
                                     ("pin_b", pin, (0, 25, 0), (0, 0, 1), (1, 0, 0))])
    root = Node("ia1", children=[("pair", sub, (60, 0, 0), (0, -1, 0), (1, 0, 0)),
                                 ("block_1", block, (0, 0, 40), (0, 0, 1), (1, 0, 0))])
    return assembly(root, "IA1 two levels")


def ia2():
    """One part 'key' placed three times: 90 degrees about z, 180 degrees about x, 120 degrees about (1, 1, 1)."""
    key = Node("key", [((0, 0, 0), (10, 4, 2))])
    root = Node("ia2", children=[("about_z", key, (0, 0, 0), (0, 0, 1), (0, 1, 0)),
                                 ("about_x", key, (40, 0, 0), (0, 0, -1), (1, 0, 0)),
                                 ("about_111", key, (0, 40, 0), (1, 0, 0), (0, 1, 0))])
    return assembly(root, "IA2 one part three turns")


def ia5_instances():
    """65 placements of one 2 mm box along x, 5 mm apart."""
    cube = Node("cube", [((0, 0, 0), (2, 2, 2))])
    return assembly(Node("ia5a", children=[(f"cube_{i + 1}", cube, (5 * i, 0, 0), (0, 0, 1), (1, 0, 0))
                                           for i in range(65)]), "IA5 65 instances")


def ia5_parts():
    """33 products of one 2 mm box each, each placed once."""
    return assembly(Node("ia5b", children=[(f"cube_{i + 1}", Node(f"cube{i + 1}", [((0, 0, 0), (2, 2, 2))]),
                                            (5 * i, 0, 0), (0, 0, 1), (1, 0, 0)) for i in range(33)]),
                    "IA5 33 part definitions")


LONG = "a" * 79 + "\\X2\\AC00\\X0\\" + "b"      # 81 characters, the 80th a Hangul syllable (U+AC00)


def ia6():
    """Names and colours: a usage name of 81 characters (Hangul at the 80th), an empty usage name, and a product
    coloured (0.2, 0.4, 0.6) placed twice."""
    tag = Node("tag", [((0, 0, 0), (8, 8, 1))], colour=(0.2, 0.4, 0.6))
    plain = Node("plain", [((0, 0, 0), (5, 5, 5))])
    root = Node("ia6", children=[(LONG, plain, (0, 0, 0), (0, 0, 1), (1, 0, 0)),
                                 ("", plain, (20, 0, 0), (0, 0, 1), (1, 0, 0)),
                                 ("tag_1", tag, (0, 20, 0), (0, 0, 1), (1, 0, 0)),
                                 ("tag_2", tag, (20, 20, 0), (0, 0, 1), (1, 0, 0))])
    return assembly(root, "IA6 names and colours")


def ia7():
    """A root product with a solid of its own (a 50 x 50 x 2 base) beside one child part placed at (10, 10, 2)."""
    post = Node("post", [((0, 0, 0), (3, 3, 20))])
    root = Node("ia7", [((0, 0, 0), (50, 50, 2))], children=[("post_1", post, (10, 10, 2), (0, 0, 1), (1, 0, 0))])
    return assembly(root, "IA7 root solid")


def ia3_mirror():
    """Part 'plate' (10 x 6 x 2) placed once as written, and once by an operator whose axes (1,0,0), (0,1,0),
    (0,0,-1) are left-handed (axis2 given: ISO 10303-42 keeps the mirror), moved by (30, 0, 0)."""
    plate = Node("plate", [((0, 0, 0), (10, 6, 2))])
    op = {"axis1": (1, 0, 0), "axis2": (0, 1, 0), "axis3": (0, 0, -1), "origin": (30, 0, 0), "scale": 1.0}
    return assembly(Node("ia3a", children=[("plate_1", plate, (0, 0, 0), (0, 0, 1), (1, 0, 0)),
                                           ("plate_mirror", plate, op)]), "IA3a mirrored placement")


def ia3_no_axis2():
    """As IA3a with axis2 left out ($): ISO 10303-42's second_proj_axis takes (0, 1, 0) for it, so the set is
    still left-handed, the same mirror."""
    plate = Node("plate", [((0, 0, 0), (10, 6, 2))])
    op = {"axis1": (1, 0, 0), "axis2": None, "axis3": (0, 0, -1), "origin": (30, 0, 0), "scale": 1.0}
    return assembly(Node("ia3b", children=[("plate_1", plate, (0, 0, 0), (0, 0, 1), (1, 0, 0)),
                                           ("plate_mirror", plate, op)]), "IA3b operator without axis2")


def ia4_scale():
    """Part 'plate' placed once as written, and once by an operator of unit right-handed axes and scale 2 at
    (30, 0, 0)."""
    plate = Node("plate", [((0, 0, 0), (10, 6, 2))])
    op = {"axis1": (1, 0, 0), "axis2": (0, 1, 0), "axis3": (0, 0, 1), "origin": (30, 0, 0), "scale": 2.0}
    return assembly(Node("ia4", children=[("plate_1", plate, (0, 0, 0), (0, 0, 1), (1, 0, 0)),
                                          ("plate_scaled", plate, op)]), "IA4 scaled placement")


def ia13():
    """Deep nesting with a reused sub-assembly: 'fastener' (bolt + nut) is placed three times in 'bracket-assy'
    (beside part 'bracket') and once directly in the root; 'bracket-assy' is placed twice in the root, the second
    turned 180 degrees about z. Instance names inside 'fastener' (bolt_1, nut_1) repeat at every use."""
    bolt = Node("bolt", [((0, 0, 0), (2, 2, 10))])
    nut = Node("nut", [((0, 0, 0), (4, 4, 2))])
    fastener = Node("fastener", children=[("bolt_1", bolt, (0, 0, 0), (0, 0, 1), (1, 0, 0)),
                                          ("nut_1", nut, (-1, -1, 8), (0, 0, 1), (1, 0, 0))])
    bracket = Node("bracket", [((0, 0, 0), (40, 10, 4))])
    bracket_assy = Node("bracket-assy", children=[(f"fastener_{i + 1}", fastener, (5 + 15 * i, 4, -6), (0, 0, 1),
                                                   (1, 0, 0)) for i in range(3)]
                        + [("bracket_1", bracket, (0, 0, 0), (0, 0, 1), (1, 0, 0))])
    root = Node("ia13", children=[("bracket_assy_1", bracket_assy, (0, 0, 0), (0, 0, 1), (1, 0, 0)),
                                  ("bracket_assy_2", bracket_assy, (100, 50, 0), (0, 0, 1), (-1, 0, 0)),
                                  ("fastener_loose", fastener, (0, 80, 0), (0, 0, 1), (1, 0, 0))])
    return assembly(root, "IA13 deep nesting with a reused sub-assembly")


def ia14():
    """One product 'trio' of three boxes in one shape representation, placed twice (the second at (0, 30, 0))."""
    trio = Node("trio", [((0, 0, 0), (5, 5, 5)), ((10, 0, 0), (5, 5, 5)), ((20, 0, 0), (5, 5, 10))])
    return assembly(Node("ia14", children=[("trio_1", trio, (0, 0, 0), (0, 0, 1), (1, 0, 0)),
                                           ("trio_2", trio, (0, 30, 0), (0, 0, 1), (1, 0, 0))]),
                    "IA14 one product of three solids")


def ia15():
    """Product identity: 'left' and 'right' have identical boxes but are two products; product 'shared' is placed
    under two different sub-assembly products 'sub-a' and 'sub-b'."""
    left = Node("left", [((0, 0, 0), (6, 6, 6))])
    right = Node("right", [((0, 0, 0), (6, 6, 6))])
    shared = Node("shared", [((0, 0, 0), (3, 3, 3))])
    sub_a = Node("sub-a", children=[("shared_a", shared, (0, 0, 0), (0, 0, 1), (1, 0, 0))])
    sub_b = Node("sub-b", children=[("shared_b", shared, (0, 0, 10), (0, 0, 1), (1, 0, 0))])
    root = Node("ia15", children=[("left_1", left, (0, 0, 0), (0, 0, 1), (1, 0, 0)),
                                  ("right_1", right, (20, 0, 0), (0, 0, 1), (1, 0, 0)),
                                  ("sub_a_1", sub_a, (0, 20, 0), (0, 0, 1), (1, 0, 0)),
                                  ("sub_b_1", sub_b, (20, 20, 0), (0, 0, 1), (1, 0, 0))])
    return assembly(root, "IA15 product identity")


def ia16():
    """An inch assembly: part 'block' (2 x 1 x 0.5 in) at the origin and at (3, 0, 1) in turned 90 degrees about
    z; every length in mm is the inch value times 25.4 exactly."""
    block = Node("block", [((0, 0, 0), (2, 1, 0.5))])
    root = Node("ia16", children=[("block_1", block, (0, 0, 0), (0, 0, 1), (1, 0, 0)),
                                  ("block_2", block, (3, 0, 1), (0, 0, 1), (0, 1, 0))])
    return assembly(root, "IA16 inch assembly", inch=True)


def ia11():
    """A sub-assembly with a body of its own, and a product placed at the root and below it: sub-assembly 'frame'
    holds a 20 x 20 x 2 base of its own and places part 'peg' (2 x 2 x 8) at (9, 9, 2); the root places 'frame' at the
    origin and again at (50, 0, 0) turned 90 degrees about z, and places 'peg' directly at (0, 40, 0)."""
    peg = Node("peg", [((0, 0, 0), (2, 2, 8))])
    frame = Node("frame", [((0, 0, 0), (20, 20, 2))], children=[("peg_in_frame", peg, (9, 9, 2), (0, 0, 1),
                                                                (1, 0, 0))])
    root = Node("ia11", children=[("frame_1", frame, (0, 0, 0), (0, 0, 1), (1, 0, 0)),
                                  ("frame_2", frame, (50, 0, 0), (0, 0, 1), (0, 1, 0)),
                                  ("peg_root", peg, (0, 40, 0), (0, 0, 1), (1, 0, 0))])
    return assembly(root, "IA11 sub-assembly body and a product at two levels")


def ia1_replaced():
    """IA1 as the replacing file of IA18-IA20, made at test time and not stored: the same products and usages, with
    sub-assembly pin-pair moved to (65, 0, 0) and part block moved to (0, 0, 45)."""
    pin = Node("pin", [((0, 0, 0), (4, 6, 12))])
    block = Node("block", [((0, 0, 0), (30, 20, 10))])
    sub = Node("pin-pair", children=[("pin_a", pin, (0, 0, 0), (0, 0, 1), (1, 0, 0)),
                                     ("pin_b", pin, (0, 25, 0), (0, 0, 1), (1, 0, 0))])
    root = Node("ia1", children=[("pair", sub, (65, 0, 0), (0, -1, 0), (1, 0, 0)),
                                 ("block_1", block, (0, 0, 45), (0, 0, 1), (1, 0, 0))])
    return assembly(root, "IA1 two levels")


CASES = {"ia1_two_levels.step": ia1, "ia2_three_turns.step": ia2, "ia5_65_instances.step": ia5_instances,
         "ia5_33_parts.step": ia5_parts, "ia6_names_colours.step": ia6, "ia7_root_solid.step": ia7,
         "ia3a_mirror.step": ia3_mirror, "ia3b_operator_no_axis2.step": ia3_no_axis2, "ia4_scale.step": ia4_scale,
         "ia13_deep_nesting.step": ia13, "ia14_three_solids.step": ia14, "ia15_identity.step": ia15,
         "ia16_inch.step": ia16, "ia11_body_and_two_levels.step": ia11}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    out_dir = OUT / "stage10"
    expected, bad = {}, []
    for name, make in CASES.items():
        text, listing = make()
        data, path = encode(text), out_dir / name
        expected[name] = {"sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data), **listing}
        if args.check:
            if not path.exists() or path.read_bytes() != data:
                bad.append(name)
        else:
            out_dir.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
        print(f"{name} {len(data)} {expected[name]['sha256']} products {len(listing['products'])} "
              f"occurrences {len(listing['occurrences'])}")
    text, listing = ia1_replaced()      # IA18-IA20's replacing file: its expected listing only, the file not stored
    expected["ia1_replaced (generated, not stored)"] = {"sha256": hashlib.sha256(encode(text)).hexdigest(),
                                                        "bytes": len(encode(text)), **listing}
    body = json.dumps(expected, indent=1) + "\n"
    target = out_dir / EXPECTED.name
    if args.check:
        if not target.exists() or target.read_text(encoding="utf-8") != body:
            bad.append(EXPECTED.name)
    else:
        target.write_text(body, encoding="utf-8")
    if bad:
        raise SystemExit(f"differs from the generator: {', '.join(bad)}")


if __name__ == "__main__":
    main()
