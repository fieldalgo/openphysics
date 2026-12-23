# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The stage 10 assembly corpus (cad_stage10_assembly_cases.json) checked apart from any reader of contract
version 16 section 4.2: the stored STEP files are the generator's bytes with the SHA-256 the cases name, every case
has its required keys, and each file's product tree, read back here by regular expressions from its own
NEXT_ASSEMBLY_USAGE_OCCURRENCE, ITEM_DEFINED_TRANSFORMATION and CARTESIAN_TRANSFORMATION_OPERATOR_3D entities,
composes to the placements and placed boxes the cases record. Registered cases are not run here."""
import hashlib
import importlib.util
import json
import math
import re
from pathlib import Path

import pytest

HERE = Path(__file__).parent
ROOT = HERE.parent.parent
DATA = HERE / "data" / "cad_step" / "stage10"
CORPUS = json.loads((HERE / "cad_stage10_assembly_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
EXPECTED = json.loads((DATA / "cad_assembly_step_expected.json").read_text(encoding="utf-8"))
STORED = sorted(p.name for p in DATA.glob("*.step"))


def generator():
    spec = importlib.util.spec_from_file_location("cad_assembly_step_fixtures",
                                                  ROOT / "studies" / "cad_assembly_step_fixtures.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_ids_and_required_keys():
    ids = [c["id"] for c in CORPUS["cases"]]
    assert len(ids) == len(set(ids))
    assert set(ids) == {f"IA{i}" for i in range(1, 22)} | {"PA1", "PA2"}
    for c in CORPUS["cases"]:
        assert {"id", "title", "contract", "expect"} <= set(c), c["id"]
        assert c["title"] and c["contract"], c["id"]
        sources = [k for k in ("file", "fixture", "fixtures") if k in c]
        assert sources, c["id"]


def test_stored_files_are_named_by_the_cases_with_their_sha256():
    named = {}
    for c in CORPUS["cases"]:
        for f in ([c] if "file" in c else []) + [f for f in c.get("fixtures", []) if isinstance(f, dict)]:
            named[Path(f["file"]).name] = f["sha256"]
    assert sorted(named) == STORED
    for name in STORED:
        data = (DATA / name).read_bytes()
        assert hashlib.sha256(data).hexdigest() == named[name] == EXPECTED[name]["sha256"], name
        assert len(data) == EXPECTED[name]["bytes"], name


def test_files_are_the_generators_bytes():
    g = generator()
    for name, make in g.CASES.items():
        text, listing = make()
        assert (DATA / name).read_bytes() == g.encode(text), name
        assert listing["products"] == EXPECTED[name]["products"], name
    text, _ = g.ia1_replaced()
    assert hashlib.sha256(g.encode(text)).hexdigest() == EXPECTED["ia1_replaced (generated, not stored)"]["sha256"]


def test_public_fixtures_are_named_not_stored():
    for cid in ("PA1", "PA2"):
        f = CASES[cid]["fixture"]
        assert f["stored"] is False and re.fullmatch(r"[0-9a-f]{64}", f["sha256"]) and f["url"].startswith("https://")
        assert not any(f["sha256"] == hashlib.sha256((DATA / n).read_bytes()).hexdigest() for n in STORED)


# ------------------------------------------------------------------ the files' own product tree, read back

def _entities(text):
    return dict(re.findall(r"^#(\d+)=(.*);$", text, re.MULTILINE))


def _refs(s):
    return [int(x) for x in re.findall(r"#(\d+)", s)]


def _numbers(s):
    return [float(x) for x in re.findall(r"[-+]?\d+\.?\d*(?:[Ee][-+]?\d+)?", s)]


def _vec(ent, i):
    return _numbers(re.search(r"\(([^()]*)\)\)\s*$", ent[str(i)]).group(1))


def _unit(v):
    n = math.sqrt(sum(c * c for c in v))
    return [c / n for c in v]


def _axis_frame(ent, i):
    """An AXIS2_PLACEMENT_3D as (R, t), columns x, z x x, z."""
    p, z, x = _refs(ent[str(i)])
    t, z, x = _vec(ent, p), _unit(_vec(ent, z)), _vec(ent, x)
    x = _unit([a - sum(xx * zz for xx, zz in zip(x, z)) * b for a, b in zip(x, z)])
    y = [z[1] * x[2] - z[2] * x[1], z[2] * x[0] - z[0] * x[2], z[0] * x[1] - z[1] * x[0]]
    return [[x[k], y[k], z[k]] for k in range(3)], t


def _invert(f):
    r, t = f
    rt = [[r[j][i] for j in range(3)] for i in range(3)]
    return rt, [-sum(rt[i][k] * t[k] for k in range(3)) for i in range(3)]


def _compose(a, b):
    (ra, ta), (rb, tb) = a, b
    return ([[sum(ra[i][k] * rb[k][j] for k in range(3)) for j in range(3)] for i in range(3)],
            [ta[i] + sum(ra[i][k] * tb[k] for k in range(3)) for i in range(3)])


def _operator_frame(ent, body):
    """A CARTESIAN_TRANSFORMATION_OPERATOR_3D('', '', axis1, axis2, origin, scale, axis3) by the geometry schema:
    u3 = axis3, u1 = axis1 less its u3 part, u2 = axis2 (or (0, 1, 0) when $) less its u3 and u1 parts."""
    args = re.match(r"CARTESIAN_TRANSFORMATION_OPERATOR_3D\('[^']*','[^']*',(.*)\)$", body).group(1).split(",")
    a1, a2, origin, scale, a3 = args
    u3 = _unit(_vec(ent, int(a3[1:])))
    v1 = _vec(ent, int(a1[1:]))
    u1 = _unit([a - sum(p * q for p, q in zip(v1, u3)) * b for a, b in zip(v1, u3)])
    v2 = [0.0, 1.0, 0.0] if a2 == "$" else _vec(ent, int(a2[1:]))
    d3, d1 = sum(p * q for p, q in zip(v2, u3)), sum(p * q for p, q in zip(v2, u1))
    u2 = _unit([v2[k] - d3 * u3[k] - d1 * u1[k] for k in range(3)])
    k = float(scale)
    return [[k * u1[i], k * u2[i], k * u3[i]] for i in range(3)], _vec(ent, int(origin[1:]))


def read_tree(text):
    """Every occurrence of a product holding solids, depth first in usage order: (path, product, R, t, boxes)."""
    ent = _entities(text)
    name = {}
    for i, v in ent.items():
        if v.startswith("PRODUCT_DEFINITION("):
            product = _refs(ent[str(_refs(v)[0])])[0]                      # formation -> product
            name[int(i)] = re.match(r"PRODUCT\('([^']*)'", ent[str(product)]).group(1)
    shape_of = {int(i): _refs(v)[0] for i, v in ent.items() if v.startswith("PRODUCT_DEFINITION_SHAPE(")}
    rep_of = {}
    for v in ent.values():
        if v.startswith("SHAPE_DEFINITION_REPRESENTATION("):
            shape, rep = _refs(v)
            rep_of[shape_of[shape]] = rep
    breps = {}
    for v in ent.values():
        if v.startswith("SHAPE_REPRESENTATION_RELATIONSHIP("):
            a, b = _refs(v)
            breps.setdefault(a, []).append(b)
    children = {}
    for i, v in sorted(ent.items(), key=lambda kv: int(kv[0])):
        if v.startswith("NEXT_ASSEMBLY_USAGE_OCCURRENCE("):
            parent, child = _refs(v)[:2]
            children.setdefault(parent, []).append((int(i), child))
    transform = {}
    for v in ent.values():
        if v.startswith("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION("):
            relation, usage_shape = _refs(v)
            t = re.search(r"REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION\(#(\d+)\)", ent[str(relation)]).group(1)
            body = ent[t]
            if body.startswith("ITEM_DEFINED_TRANSFORMATION("):
                child_axis, parent_axis = _refs(body)
                frame = _compose(_axis_frame(ent, parent_axis), _invert(_axis_frame(ent, child_axis)))
            else:
                frame = _operator_frame(ent, body)
            transform[shape_of[usage_shape]] = frame

    def boxes(definition):
        out = []
        for brep in breps.get(rep_of[definition], []):
            for solid in _refs(ent[str(brep)]):
                if not ent[str(solid)].startswith("MANIFOLD_SOLID_BREP("):
                    continue
                pts = [_vec(ent, _refs(ent[k])[0]) for k in _solid_vertices(ent, solid)]
                out.append(pts)
        return out

    rows = []
    roots = [d for d in name if d not in {c for kids in children.values() for _, c in kids}]
    assert len(roots) == 1

    def walk(definition, path, placed):
        own = boxes(definition)
        if own:
            rows.append((path, name[definition], placed, own))
        for k, (usage, child) in enumerate(children.get(definition, [])):
            walk(child, [*path, k], _compose(placed, transform[usage]))

    walk(roots[0], [0], ([[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]], [0.0, 0.0, 0.0]))
    return rows


def _solid_vertices(ent, solid):
    """The VERTEX_POINT ids under a MANIFOLD_SOLID_BREP, by walking its references."""
    seen, stack, out = set(), [solid], []
    while stack:
        i = stack.pop()
        if i in seen:
            continue
        seen.add(i)
        body = ent[str(i)]
        if body.startswith("VERTEX_POINT("):
            out.append(str(i))
            continue
        if body.startswith(("PLANE(", "LINE(", "AXIS2_PLACEMENT_3D(")):
            continue
        stack.extend(_refs(body))
    return out


def _placed_box(frame, pts):
    r, t = frame
    moved = [[t[a] + sum(r[a][b] * p[b] for b in range(3)) for a in range(3)] for p in pts]
    return [min(m[a] for m in moved) for a in range(3)] + [max(m[a] for m in moved) for a in range(3)]


@pytest.mark.parametrize("name", STORED)
def test_the_files_own_tree_composes_to_the_recorded_placements(name):
    text = (DATA / name).read_text(encoding="latin-1")
    rows = read_tree(text)
    want = EXPECTED[name]["occurrences"]
    unit = 25.4 if "CONVERSION_BASED_UNIT('INCH'" in text else 1.0
    assert [r[0] for r in rows] == [o["path"] for o in want]
    assert [r[1] for r in rows] == [o["product"] for o in want]
    lo = [min(b[a] for o in want for b in o["placed_boxes_mm"]) for a in range(3)]
    hi = [max(b[3 + a] for o in want for b in o["placed_boxes_mm"]) for a in range(3)]
    size = math.dist(lo, hi)
    for (path, _, (r, t), boxes), o in zip(rows, want):
        assert max(abs(r[i][j] - o["rotation_matrix"][i][j]) for i in range(3) for j in range(3)) <= 1e-12, path
        assert max(abs(unit * a - b) for a, b in zip(t, o["translation_mm"])) <= 1e-9 * size, path
        for pts, box in zip(boxes, o["placed_boxes_mm"]):
            assert max(abs(unit * a - b) for a, b in zip(_placed_box((r, t), pts), box)) <= 1e-9 * size, path


def test_cases_quote_the_recorded_occurrences():
    for c in CORPUS["cases"]:
        file = c.get("file")
        occurrences = c["expect"].get("occurrences") if isinstance(c["expect"], dict) else None
        if file and isinstance(occurrences, list):
            recorded = EXPECTED[Path(file).name]["occurrences"]
            assert [o["path"] for o in occurrences] == [o["path"] for o in recorded], c["id"]
            for o, r in zip(occurrences, recorded):
                assert o["placed_bbox_mm"] == r["placed_boxes_mm"], c["id"]
