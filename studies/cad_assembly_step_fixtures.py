# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the hand-made STEP assemblies of the CAD stage 10 acceptance cases IA1, IA2, IA5, IA6 and IA7.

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
from cad_part_step_fixtures import OUT, Writer, encode

EXPECTED = OUT / "cad_assembly_step_expected.json"


class Node:
    """A product: its own boxes [(lo, size)] and its children [(usage name, Node, origin, z, x)]."""

    def __init__(self, name, boxes=(), children=(), colour=None):
        self.name, self.boxes, self.children, self.colour = name, list(boxes), list(children), colour


def frame(origin=(0, 0, 0), z=(0, 0, 1), x=(1, 0, 0)):
    """The rigid transform of an AXIS2_PLACEMENT_3D as (R, t): columns x, z × x, z (ISO 10303-42 build_axes)."""
    zn = _unit(z)
    xn = _unit([a - _dot(x, zn) * b for a, b in zip(x, zn)])
    y = _cross(zn, xn)
    return [[xn[i], y[i], zn[i]] for i in range(3)], list(origin)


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


def assembly(root, description):
    """The Part 21 text of the tree under ``root``, and the expected listing: every product holding boxes once,
    every occurrence of one (depth first, child order) with its path and composed transform."""
    w = Writer()
    app = w.application()
    ctx = w.context()
    written = {}

    def write(node):
        if id(node) in written:
            return written[id(node)]
        definition = w.product(node.name, app)
        shape = w.add(f"PRODUCT_DEFINITION_SHAPE('','',{definition})")
        origin = w.axis()
        places = [w.axis(o, z, x) for _, _, o, z, x in node.children]
        rep = w.add(f"SHAPE_REPRESENTATION('{node.name}',({','.join([origin, *places])}),{ctx})")
        w.add(f"SHAPE_DEFINITION_REPRESENTATION({shape},{rep})")
        if node.boxes:
            solids = [w.box(lo, size, node.name) for lo, size in node.boxes]
            brep = w.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('{node.name}',({','.join([w.axis(), *solids])}),{ctx})")
            w.add(f"SHAPE_REPRESENTATION_RELATIONSHIP('','',{rep},{brep})")
            if node.colour:
                _colour(w, ctx, solids, node.colour)
        written[id(node)] = (definition, rep, origin)
        for (label, child, *_), place in zip(node.children, places):
            child_definition, child_rep, child_origin = write(child)
            usage = w.add(f"NEXT_ASSEMBLY_USAGE_OCCURRENCE('{label}','{label}','',{definition},{child_definition},$)")
            usage_shape = w.add(f"PRODUCT_DEFINITION_SHAPE('','',{usage})")
            transform = w.add(f"ITEM_DEFINED_TRANSFORMATION('','',{child_origin},{place})")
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
                                "rotation_matrix": r, "translation_mm": t,
                                "determinant": _dot(_cross([row[0] for row in r], [row[1] for row in r]),
                                                    [row[2] for row in r]),
                                "placed_boxes": [_placed_box(placed, lo, size) for lo, size in node.boxes]})
        for k, (label, child, o, z, x) in enumerate(node.children):
            walk(child, [*path, k], compose(placed, frame(o, z, x)), [*names, label])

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


CASES = {"ia1_two_levels.step": ia1, "ia2_three_turns.step": ia2, "ia5_65_instances.step": ia5_instances,
         "ia5_33_parts.step": ia5_parts, "ia6_names_colours.step": ia6, "ia7_root_solid.step": ia7}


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
