# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form measures of the CAD stage 5 acceptance corpus.

The corpus (``cad_part_cases.json``) writes each expected volume and face area as an expression in
millimetres, with pi and sqrt (``"980 + 5*pi"``). This module evaluates those expressions and computes
the same measures from each geometry's parameters, from elementary solid geometry only:

- a box w x h x d with some of its four edges along the extrusion rounded (radius r) or bevelled
  (distance c): each round removes (1 - pi/4) r^2 per unit length and is a quarter cylinder of area
  pi r L / 2; each bevel removes c^2 / 2 per unit length and is a strip of width c sqrt(2);
- the top edge of a through hole of radius R in a plate of thickness t rounded with radius r: by
  Pappus, the removed region (a square r x r less a quarter disc, area (1 - pi/4) r^2, its centroid
  (10 - 3 pi) r / (12 - 3 pi) from the wall) turns about the hole axis, and the round's area is the
  quarter circle's length times its centroid's travel;
- a planar face moved along its normal by delta: the volume changes by its area times delta and its
  four neighbours by their edge length times delta;
- a through hole whose wall is deleted: the plate is whole again;
- a box with all its edges rounded: the core grown by r (a Minkowski sum), the corners rolling-ball
  sphere octants.

Each face's chord factor (``chord``, the stage 4 rule of tolerances.chord) follows from the same
parameters: a curved face's area over its smallest radius of curvature (a cylinder's radius, a round's
radius, which is the smaller of a torus's two), a planar face's curved edge length.

Stage 5b (contract version 8): a shell's wall leaves the box (or cylinder) less its inward offset with the
open faces removed; a linear pattern's joined fins are intervals along x that merge where they overlap; a
mirror's image is the boss reflected in the plane, sides swapped; a circular hole pattern removes n discs;
a drafted box is a prismatoid, V = d/6 (A0 + 4 Am + A1), and a drafted cylinder a cone frustum. A revolved
hourglass is two cone frustums sharing a neck circle.

It imports nothing from simcase, Studio, the CAD worker or a reference tool.
"""
import ast
import math

PI = math.pi
NAMES = {"pi": math.pi}
FUNCTIONS = {"sqrt": math.sqrt, "tan": math.tan, "log": math.log}


def expr(text):
    """The value of a corpus expression: numbers, pi, + - * / **, parentheses, sqrt(), tan() (radians) and
    log() (natural)."""
    def ev(node):
        if isinstance(node, ast.Expression):
            return ev(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return float(node.value)
        if isinstance(node, ast.Name) and node.id in NAMES:
            return NAMES[node.id]
        if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow)):
            a, b = ev(node.left), ev(node.right)
            op = type(node.op)
            return (a + b if op is ast.Add else a - b if op is ast.Sub else a * b if op is ast.Mult
                    else a / b if op is ast.Div else a ** b)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return -ev(node.operand)
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in FUNCTIONS
                and len(node.args) == 1):
            return FUNCTIONS[node.func.id](ev(node.args[0]))
        raise ValueError(f"not a corpus expression: {text!r}")
    return ev(ast.parse(str(text), mode="eval"))


# ---- shapes: each returns {"volume", "faces": {reference: area}, "bbox": [x0, y0, z0, x1, y1, z1]} --------

def box(p):
    """w x h x d on XY at the origin; sides named by ``lines`` (bottom y = 0, right x = w, top y = h, left x = 0)."""
    w, h, d, pre = p["width"], p["height"], p["depth"], p["prefix"]
    lines = {"bottom": "bottom", "right": "right", "top": "top", "left": "left", **p.get("lines", {})}
    faces = {f"{pre}/start": w * h, f"{pre}/end": w * h,
             f"{pre}/side/{lines['bottom']}": w * d, f"{pre}/side/{lines['top']}": w * d,
             f"{pre}/side/{lines['right']}": h * d, f"{pre}/side/{lines['left']}": h * d}
    return {"volume": w * h * d, "faces": faces, "bbox": [0, 0, 0, w, h, d]}


#: the two sides that meet at each corner edge along the extrusion
CORNERS = {"bottom-right": ("bottom", "right"), "right-top": ("right", "top"),
           "top-left": ("top", "left"), "left-bottom": ("left", "bottom")}


def box_edges(p):
    """A box with corner edges along the extrusion rounded (``fillet``, radius) or bevelled (``chamfer``,
    distance). ``edges`` maps an edge entry ID to its corner; the new faces are <body>/<feature>/round/<ID>
    or /bevel/<ID>."""
    out = box(p)
    d, size, pre, feature = p["depth"], p["size"], p["prefix"], p["feature"]
    lines = {"bottom": "bottom", "right": "right", "top": "top", "left": "left", **p.get("lines", {})}
    cut = (1 - PI / 4) * size ** 2 if p["kind"] == "fillet" else size ** 2 / 2
    for entry, corner in p["edges"].items():
        out["volume"] -= cut * d
        for cap in ("start", "end"):
            out["faces"][f"{pre}/{cap}"] -= cut
        for side in CORNERS[corner]:
            out["faces"][f"{pre}/side/{lines[side]}"] -= size * d
        if p["kind"] == "fillet":
            out["faces"][f"{feature}/round/{entry}"] = PI * size * d / 2
        else:
            out["faces"][f"{feature}/bevel/{entry}"] = math.sqrt(2) * size * d
    return out


def plate_hole(p):
    """Plate w x h x t with a through hole of diameter D (wall ``wall``), as stage 4 plate_hole."""
    w, h, t, R, pre = p["width"], p["height"], p["thickness"], p["diameter"] / 2, p["prefix"]
    hole = PI * R * R
    faces = {f"{pre}/start": w * h - hole, f"{pre}/end": w * h - hole,
             f"{pre}/side/bottom": w * t, f"{pre}/side/top": w * t,
             f"{pre}/side/right": h * t, f"{pre}/side/left": h * t,
             p["wall"]: 2 * PI * R * t}
    return {"volume": w * h * t - hole * t, "faces": faces, "bbox": [0, 0, 0, w, h, t]}


def plate_hole_fillet(p):
    """plate_hole with the edge of the hole on the end cap rounded with radius r (Pappus)."""
    out = plate_hole(p)
    R, t, r, pre = p["diameter"] / 2, p["thickness"], p["radius"], p["prefix"]
    area = (1 - PI / 4) * r * r
    xbar = (10 - 3 * PI) / (12 - 3 * PI) * r
    out["volume"] -= 2 * PI * (R + xbar) * area
    out["faces"][f"{pre}/end"] -= PI * ((R + r) ** 2 - R * R)
    out["faces"][p["wall"]] = 2 * PI * R * (t - r)
    out["faces"][f"{p['feature']}/round/{p['edge']}"] = 2 * PI * r * ((R + r) * PI / 2 - r)
    return out


def plate_hole_deleted(p):
    """plate_hole whose hole wall is deleted: the whole plate."""
    out = box({"width": p["width"], "height": p["height"], "depth": p["thickness"], "prefix": p["prefix"]})
    return out


def box_offset(p):
    """A box whose cap ``end`` (z = d) or ``start`` moves outward by delta (negative: inward)."""
    out = box(p)
    w, h, delta, pre = p["width"], p["height"], p["delta"], p["prefix"]
    out["volume"] += w * h * delta
    lines = {"bottom": "bottom", "right": "right", "top": "top", "left": "left", **p.get("lines", {})}
    for side, length in (("bottom", w), ("top", w), ("right", h), ("left", h)):
        out["faces"][f"{pre}/side/{lines[side]}"] += length * delta
    if p["cap"] == "end":
        out["bbox"][5] += delta
    else:
        out["bbox"][2] -= delta
    return out


def tilted_box(p):
    """A box on a workplane through the origin with x axis (1, 0, 0) and unit normal (0, -s, c), s and c
    corpus expressions: its box in world coordinates is the hull of the eight corners."""
    out = box(p)
    s, c = expr(p["sin"]), expr(p["cos"])
    w, h, d = p["width"], p["height"], p["depth"]
    pts = []
    for x in (0, w):
        for y in (0, h):
            for z in (0, d):
                # world = x * (1, 0, 0) + y * (0, c, s) + z * (0, -s, c)
                pts.append((x, y * c - z * s, y * s + z * c))
    out["bbox"] = [min(q[i] for q in pts) for i in range(3)] + [max(q[i] for q in pts) for i in range(3)]
    return out


def rounded_box(p):
    """A box w x h x d with all twelve edges rounded with radius r in one fillet: the core
    (w - 2r)(h - 2r)(d - 2r) grown by r (a Minkowski sum). Each round is a quarter cylinder over its edge
    less 2r; the eight corners are rolling-ball sphere octants with no source, so no reference
    (``unreferenced``, 4 pi r^2 together)."""
    w, h, d, r, pre, feature = p["width"], p["height"], p["depth"], p["radius"], p["prefix"], p["feature"]
    a, b, c = w - 2 * r, h - 2 * r, d - 2 * r
    lines = {"bottom": "bottom", "right": "right", "top": "top", "left": "left"}
    faces = {f"{pre}/start": a * b, f"{pre}/end": a * b, f"{pre}/side/{lines['bottom']}": a * c,
             f"{pre}/side/{lines['top']}": a * c, f"{pre}/side/{lines['right']}": b * c,
             f"{pre}/side/{lines['left']}": b * c}
    for entry, length in p["edges"].items():
        faces[f"{feature}/round/{entry}"] = PI * r * (length - 2 * r) / 2
    volume = a * b * c + 2 * r * (a * b + b * c + a * c) + PI * r * r * (a + b + c) + 4 / 3 * PI * r ** 3
    return {"volume": volume, "faces": faces, "bbox": [0, 0, 0, w, h, d], "unreferenced": 4 * PI * r * r}


def imported_box(p):
    """A box read from a STEP file: faces named <body>/<import>/face/<entity number>."""
    w, h, d = p["size"]
    x0, y0, z0 = p.get("origin", (0, 0, 0))
    n = p["faces"]
    faces = {n["x0"]: h * d, n["x1"]: h * d, n["y0"]: w * d, n["y1"]: w * d, n["z0"]: w * h, n["z1"]: w * h}
    faces = {f"{p['prefix']}/face/{k}": v for k, v in faces.items()}
    return {"volume": w * h * d, "faces": faces, "bbox": [x0, y0, z0, x0 + w, y0 + h, z0 + d]}


def imported_box_edges(p):
    """imported_box with edges along z (between the x and y faces) bevelled or rounded."""
    out = imported_box(p)
    w, h, d = p["size"]
    size, n, pre = p["size_edge"], p["faces"], p["prefix"]
    cut = (1 - PI / 4) * size ** 2 if p["kind"] == "fillet" else size ** 2 / 2
    for entry, (a, b) in p["edges"].items():
        out["volume"] -= cut * d
        for cap in ("z0", "z1"):
            out["faces"][f"{pre}/face/{n[cap]}"] -= cut
        for side in (a, b):
            out["faces"][f"{pre}/face/{n[side]}"] -= size * d
        name = "round" if p["kind"] == "fillet" else "bevel"
        out["faces"][f"{p['feature']}/{name}/{entry}"] = (PI * size * d / 2 if p["kind"] == "fillet"
                                                         else math.sqrt(2) * size * d)
    return out


def imported_box_offset(p):
    out = imported_box(p)
    w, h, d = p["size"]
    delta, n, pre = p["delta"], p["faces"], p["prefix"]
    out["volume"] += w * h * delta
    for side, length in (("x0", h), ("x1", h), ("y0", w), ("y1", w)):
        out["faces"][f"{pre}/face/{n[side]}"] += length * delta
    out["bbox"][5] += delta
    return out


def grooved(p):
    """The grooved cylinder of grooved_two_bands.step: r = 5, z 0-10, a ring groove r 3-5, z 4-6. Its outer
    wall is one STEP face read as two bands, a group (``groups``: the reference and each band's area).
    ``top_offset`` moves the top disc up; ``top_fillet`` rounds the edge between the top disc and the upper
    band with that radius (the removed ring by Pappus, as plate_hole_fillet, but on a convex outer edge)."""
    R, pre = 5.0, p["prefix"]
    n = p["faces"]
    top = 10.0 + p.get("top_offset", 0.0)
    r = p.get("top_fillet", 0.0)
    upper = 2 * PI * R * (top - 6 - r)
    faces = {f"{pre}/face/{n['bottom']}": PI * R * R, f"{pre}/face/{n['top']}": PI * (R - r) ** 2,
             f"{pre}/face/{n['floor']}": PI * (R * R - 9), f"{pre}/face/{n['ceiling']}": PI * (R * R - 9),
             f"{pre}/face/{n['core']}": 2 * PI * 3 * 2}
    volume = PI * R * R * top - PI * (R * R - 9) * 2
    if r:
        area = (1 - PI / 4) * r * r
        xbar = (10 - 3 * PI) / (12 - 3 * PI) * r
        volume -= 2 * PI * (R - xbar) * area
        faces[f"{p['feature']}/round/{p['edge']}"] = 2 * PI * r * ((R - r) * PI / 2 + r)
    groups = {f"{pre}/face/{n['wall']}": [2 * PI * R * 4, upper]}
    return {"volume": volume, "faces": faces, "groups": groups, "bbox": [-R, -R, 0, R, R, top]}


def shell_box(p):
    """Stage 5b: a box w x h x d hollowed inward to wall t with its end cap (z = d) open. The outer faces
    keep their areas but the end cap, which goes; the rim around the opening (no source) is
    w h - (w - 2t)(h - 2t); each inner wall is the offset of one outer face, named under <shell>/inner/."""
    w, h, d, t, pre, sh = p["width"], p["height"], p["depth"], p["thickness"], p["prefix"], p["shell"]
    out = box(p)
    del out["faces"][f"{pre}/end"]
    tail = pre.split("/", 1)[1]
    iw, ih, idep = w - 2 * t, h - 2 * t, d - t
    inner = {"start": iw * ih, "side/bottom": iw * idep, "side/top": iw * idep, "side/right": ih * idep,
             "side/left": ih * idep}
    for k, v in inner.items():
        out["faces"][f"{sh}/inner/{tail}/{k}"] = v
    out["volume"] = w * h * d - iw * ih * idep
    out["unreferenced"] = w * h - iw * ih
    return out


def shell_imported_box(p):
    """Stage 5b: imported_box hollowed inward to wall t with its face z1 open: as shell_box, the faces named
    by their STEP entity numbers, the inner walls under <shell>/inner/import<n>/face/<n>."""
    w, h, d = p["size"]
    t, n, pre, sh = p["thickness"], p["faces"], p["prefix"], p["shell"]
    out = imported_box(p)
    del out["faces"][f"{pre}/face/{n['z1']}"]
    tail = pre.split("/", 1)[1]
    iw, ih, idep = w - 2 * t, h - 2 * t, d - t
    for k, v in (("z0", iw * ih), ("y0", iw * idep), ("y1", iw * idep), ("x0", ih * idep), ("x1", ih * idep)):
        out["faces"][f"{sh}/inner/{tail}/face/{n[k]}"] = v
    out["volume"] = w * h * d - iw * ih * idep
    out["unreferenced"] = w * h - iw * ih
    return out


def shell_cylinder(p):
    """Stage 5b: a cylinder of radius R and height H hollowed inward to wall t, with the caps in ``open``
    (end, or start and end) open: the cavity has radius R - t and reaches t from each closed cap. Rims
    (no source) are pi (R^2 - (R - t)^2) each; the inner wall and an inner cap are the offsets of the
    outer wall and a closed cap."""
    R, H, t, pre, sh, rim = p["radius"], p["height"], p["thickness"], p["prefix"], p["shell"], p["rim"]
    tail = pre.split("/", 1)[1]
    opened = set(p["open"])
    closed = [c for c in ("start", "end") if c not in opened]
    r, depth = R - t, H - t * len(closed)
    faces = {f"{pre}/side/{rim}": 2 * PI * R * H, f"{sh}/inner/{tail}/side/{rim}": 2 * PI * r * depth}
    for c in closed:
        faces[f"{pre}/{c}"] = PI * R * R
        faces[f"{sh}/inner/{tail}/{c}"] = PI * r * r
    return {"volume": PI * R * R * H - PI * r * r * depth, "faces": faces, "bbox": [-R, -R, 0, R, R, H],
            "unreferenced": len(opened) * PI * (R * R - r * r)}


def fins(p):
    """Stage 5b: a base w x h x b (z 0..b) with a join feature, a box fin fw x fh x fd standing on the base
    top at x = x0 (y centred), repeated by a linear pattern along x (``spacing``, ``count``). The union of
    the fins along x is a set of intervals; fins that overlap merge (their faces lose their references,
    version 5), fins that stand apart keep their own (copy k under <pattern>/<k>/)."""
    w, h, b = p["width"], p["height"], p["base"]
    fw, fh, fd, x0, s, n = p["fin_width"], p["fin_height"], p["fin_depth"], p["x0"], p["spacing"], p["count"]
    pre, fpre, pat = p["prefix"], p["fin_prefix"], p["pattern"]
    xs = [x0 + k * s for k in range(n)]
    runs = []  # merged x intervals with the copies they hold
    for k, x in enumerate(xs):
        if runs and x <= runs[-1][1] + 1e-12:
            runs[-1][1] = max(runs[-1][1], x + fw); runs[-1][2].append(k)
        else:
            runs.append([x, x + fw, [k]])
    covered = sum(r[1] - r[0] for r in runs)
    faces = {f"{pre}/start": w * h, f"{pre}/end": w * h - covered * fh,
             f"{pre}/side/bottom": w * b, f"{pre}/side/top": w * b, f"{pre}/side/right": h * b,
             f"{pre}/side/left": h * b}
    fl = {"bottom": "bottom", "right": "right", "top": "top", "left": "left", **p.get("fin_lines", {})}
    side = lambda face: face if face == "end" else "side/" + fl[face.split("/")[1]]
    name = lambda k, face: f"{fpre}/{side(face)}" if k == 0 else f"{pat}/{k}/{fpre.split('/', 1)[1]}/{side(face)}"
    unref = 0.0
    for lo, hi, ks in runs:
        L = hi - lo
        if len(ks) == 1:
            k = ks[0]
            faces[name(k, "end")] = fw * fh
            faces[name(k, "side/bottom")] = fw * fd
            faces[name(k, "side/top")] = fw * fd
        else:
            unref += L * fh + 2 * L * fd
        faces[name(ks[0], "side/left")] = fh * fd
        faces[name(ks[-1], "side/right")] = fh * fd
    out = {"volume": w * h * b + covered * fh * fd, "faces": faces, "bbox": [0, 0, 0, w, h, b + fd]}
    if unref:
        out["unreferenced"] = unref
    return out


def plate_holes_circular(p):
    """Stage 5b: a plate w x h x t centred on the origin with a through hole of diameter D at distance c
    from the centre, repeated by a circular pattern about the z axis (``count`` holes over 360 degrees):
    V = w h t - n pi r^2 t; each wall 2 pi r t under <pattern>/<k>/."""
    w, h, t, r, n = p["width"], p["height"], p["thickness"], p["diameter"] / 2, p["count"]
    pre, wall, pat = p["prefix"], p["wall"], p["pattern"]
    holes = n * PI * r * r
    faces = {f"{pre}/start": w * h - holes, f"{pre}/end": w * h - holes, f"{pre}/side/bottom": w * t,
             f"{pre}/side/top": w * t, f"{pre}/side/right": h * t, f"{pre}/side/left": h * t}
    tail = wall.split("/", 1)[1]
    for k in range(n):
        faces[wall if k == 0 else f"{pat}/{k}/{tail}"] = 2 * PI * r * t
    return {"volume": w * h * t - holes * t, "faces": faces, "bbox": [-w / 2, -h / 2, 0, w / 2, h / 2, t]}


def boss_mirror(p):
    """Stage 5b: a base w x h x b with a box boss (x a..a+bw, y centred, height bd) joined on its top and
    mirrored in the plane x = m: the boss and its image are the intervals [a, a+bw] and [2m-a-bw, 2m-a];
    apart they keep their faces (the image under <pattern>/1/, its left and right sides swapped), joined
    they merge into one boss whose touching faces have no reference."""
    w, h, b, a, bw, bh, bd, m = (p[k] for k in ("width", "height", "base", "x0", "boss_width", "boss_height",
                                                  "boss_depth", "plane_x"))
    pre, bpre, pat = p["prefix"], p["boss_prefix"], p["pattern"]
    lo1, hi1, lo2, hi2 = a, a + bw, 2 * m - a - bw, 2 * m - a
    tail = bpre.split("/", 1)[1]
    bl = {"bottom": "bottom", "right": "right", "top": "top", "left": "left", **p.get("boss_lines", {})}
    faces = {f"{pre}/start": w * h, f"{pre}/side/bottom": w * b, f"{pre}/side/top": w * b,
             f"{pre}/side/right": h * b, f"{pre}/side/left": h * b}
    if hi1 < lo2 - 1e-12:
        L = 2 * bw
        for fp in (bpre, f"{pat}/1/{tail}"):
            faces[f"{fp}/end"] = bw * bh
            faces[f"{fp}/side/{bl['bottom']}"] = bw * bd
            faces[f"{fp}/side/{bl['top']}"] = bw * bd
            faces[f"{fp}/side/{bl['right']}"] = bh * bd
            faces[f"{fp}/side/{bl['left']}"] = bh * bd
        unref = 0.0
    else:
        # joined: the union's two end faces are the outermost of the four x-facing faces; a mirror swaps
        # sides, so the image of the left side faces +x at 2m - a and the image of the right faces -x
        L = max(hi1, hi2) - min(lo1, lo2)
        lows = {lo1: f"{bpre}/side/{bl['left']}", lo2: f"{pat}/1/{tail}/side/{bl['right']}"}
        highs = {hi1: f"{bpre}/side/{bl['right']}", hi2: f"{pat}/1/{tail}/side/{bl['left']}"}
        unref = L * bh + 2 * L * bd
        for ends, edge in ((lows, min(lo1, lo2)), (highs, max(hi1, hi2))):
            if abs(lo1 - lo2) < 1e-12 if ends is lows else abs(hi1 - hi2) < 1e-12:
                unref += bh * bd  # two coplanar end faces merge
            else:
                faces[ends[edge]] = bh * bd
    faces[f"{pre}/end"] = w * h - L * bh
    out = {"volume": w * h * b + L * bh * bd, "faces": faces, "bbox": [0, 0, 0, w, h, b + bd]}
    if unref:
        out["unreferenced"] = unref
    return out


def draft_box(p):
    """Stage 5b: a box w x h x d on XY whose four sides are drafted by an angle with tan = ``tan`` about
    the neutral plane z = 0, narrowing along +z: the top is (w - 2 d tan)(h - 2 d tan); the solid is a
    prismatoid, V = d/6 (A0 + 4 Am + A1); each side a trapezoid of slant height d / cos."""
    w, h, d, tn, pre = p["width"], p["height"], p["depth"], p["tan"], p["prefix"]
    slant = d * math.sqrt(1 + tn * tn)
    w1, h1, wm, hm = w - 2 * d * tn, h - 2 * d * tn, w - d * tn, h - d * tn
    faces = {f"{pre}/start": w * h, f"{pre}/end": w1 * h1,
             f"{pre}/side/bottom": (w + w1) / 2 * slant, f"{pre}/side/top": (w + w1) / 2 * slant,
             f"{pre}/side/right": (h + h1) / 2 * slant, f"{pre}/side/left": (h + h1) / 2 * slant}
    return {"volume": d / 6 * (w * h + 4 * wm * hm + w1 * h1), "faces": faces,
            "bbox": [0, 0, 0, w, h, d]}


def draft_cylinder(p):
    """Stage 5b: a cylinder of radius R and height H whose side is drafted (tan) about z = 0, narrowing
    along +z: a cone frustum, r = R - H tan, V = pi H / 3 (R^2 + R r + r^2), lateral pi (R + r) H / cos."""
    R, H, tn, pre, rim = p["radius"], p["height"], p["tan"], p["prefix"], p["rim"]
    r = R - H * tn
    faces = {f"{pre}/start": PI * R * R, f"{pre}/end": PI * r * r,
             f"{pre}/side/{rim}": PI * (R + r) * H * math.sqrt(1 + tn * tn)}
    return {"volume": PI * H / 3 * (R * R + R * r + r * r), "faces": faces, "bbox": [-R, -R, 0, R, R, H]}


def hourglass(p):
    """Stage 5b: a profile (0, 0) (R1, 0) (r, h1) (R2, h1 + h2) (0, h1 + h2) revolved about its axis: two cone
    frustums sharing the neck circle of radius r. Each V = pi h / 3 (R^2 + R r + r^2), each cone's area
    pi (R + r) s with s = sqrt(h^2 + (R - r)^2); the two caps pi R1^2 and pi R2^2."""
    R1, r, R2, h1, h2, pre = p["r_bottom"], p["r_neck"], p["r_top"], p["h_lower"], p["h_upper"], p["prefix"]
    s1, s2 = math.hypot(h1, R1 - r), math.hypot(h2, R2 - r)
    faces = {f"{pre}/side/lower": PI * (R1 + r) * s1, f"{pre}/side/upper": PI * (R2 + r) * s2,
             f"{pre}/side/bottom": PI * R1 * R1, f"{pre}/side/top": PI * R2 * R2}
    V = PI * h1 / 3 * (R1 * R1 + R1 * r + r * r) + PI * h2 / 3 * (R2 * R2 + R2 * r + r * r)
    R = max(R1, R2)
    return {"volume": V, "faces": faces, "bbox": [-R, 0, -R, R, h1 + h2, R]}


def sweep_tube(p):
    """Stage 5c: a circle of radius r swept along a tangent-continuous path of straight runs and circular
    arcs (``segments``: ("line", L) or ("arc", R, theta in degrees)), R > r. Pappus: each run adds
    pi r^2 L of volume and 2 pi r L of wall, each arc pi r^2 R theta and 2 pi r R theta (a torus band); the
    walls are one face group named by the profile circle, a face per path curve in path order; the caps
    are the profile's disc. The box depends on how the path lies in the world, so it is given (``bbox``,
    worked out by hand from the path in the case's text) rather than computed here."""
    r, pre, curve = p["radius"], p["prefix"], p["curve"]
    lengths = [seg[1] if seg[0] == "line" else seg[1] * math.radians(seg[2]) for seg in p["segments"]]
    L = sum(lengths)
    faces = {f"{pre}/start": PI * r * r, f"{pre}/end": PI * r * r}
    out = {"volume": PI * r * r * L, "faces": faces, "bbox": p["bbox"]}
    walls = [2 * PI * r * l for l in lengths]
    if len(walls) == 1:
        faces[f"{pre}/side/{curve}"] = walls[0]
    else:
        out["groups"] = {f"{pre}/side/{curve}": walls}
    return out


def sweep_helix(p):
    """Stage 5c: a region of area A in a plane containing the axis, its centroid at distance Rc from the
    axis, swept along a helix of n turns (a screw motion, turns not overlapping): V = A 2 pi Rc n
    (Pappus; the rise does not change the volume of a screw motion of a meridian region)."""
    return {"volume": p["area"] * 2 * PI * p["centroid_radius"] * p["turns"], "bbox": p["bbox"]}


def loft_ruled(p):
    """Stage 5c: a ruled loft between two parallel sections a height h apart whose corresponding points
    are similar about one axis (squares of sides a and b, or circles of radii a and b): the section at
    height z is similar too, its area quadratic in z, so V = h/3 (A1 + A2 + sqrt(A1 A2)) exactly, for any
    pairing that matches similar points. Walls: for squares four trapezoids, (a + b)/2 times the slant
    sqrt(h^2 + ((a - b)/2)^2); for circles a frustum pi (a + b)/2 times sqrt(h^2 + (a - b)^2) (radii)."""
    a, b, h, pre, kind = p["a"], p["b"], p["height"], p["prefix"], p["kind"]
    if kind == "square":
        A1, A2 = a * a, b * b
        slant = math.hypot(h, (a - b) / 2)
        faces = {f"{pre}/side/{line}": (a + b) / 2 * slant for line in p["lines"]}
    else:
        A1, A2 = PI * a * a, PI * b * b
        faces = {f"{pre}/side/{p['curve']}": PI * (a + b) * math.hypot(h, a - b)}
    faces[f"{pre}/start"], faces[f"{pre}/end"] = A1, A2
    return {"volume": h / 3 * (A1 + A2 + math.sqrt(A1 * A2)), "faces": faces, "bbox": p["bbox"]}


def loft_wedge(p):
    """Stage 5c: a ruled loft between two congruent rectangles of length L and width w on planes that meet
    along a line at the angle phi, each rectangle's long sides parallel to that line at distances d and
    d + w from it (corresponding corners matched). Every cross-section across the line is the same
    quadrilateral, spanned by the two width sides: area (1/2) sin(phi) ((d + w)^2 - d^2), so
    V = L (1/2) sin(phi) ((d + w)^2 - d^2). Walls: the two long ones are planar strips between parallel
    sides, L 2 x sin(phi / 2) at x = d and x = d + w; the two ends are that quadrilateral; the caps L w."""
    L, w, d, phi, pre, lines = p["length"], p["width"], p["offset"], math.radians(p["angle"]), p["prefix"], p["lines"]
    quad = 0.5 * math.sin(phi) * ((d + w) ** 2 - d * d)
    faces = {f"{pre}/start": L * w, f"{pre}/end": L * w,
             f"{pre}/side/{lines['near']}": L * 2 * d * math.sin(phi / 2),
             f"{pre}/side/{lines['far']}": L * 2 * (d + w) * math.sin(phi / 2),
             f"{pre}/side/{lines['end0']}": quad, f"{pre}/side/{lines['end1']}": quad}
    return {"volume": L * quad, "faces": faces, "bbox": p["bbox"]}


def loft_skin_circles(p):
    """Stage 5c: a loft through three coaxial circles (radii r0, r1, r2 at heights z0, z1, z2 on one axis)
    skinned by interpolation of degree 2, with the middle section at parameter 1/2 (by symmetry whenever
    the sections are equally far apart and r0 = r2, whatever rule spaces the parameters). The circles'
    rational nets are similar about the axis with equal weights, so every section of the skin is a circle
    of radius r(t), the quadratic through the three radii, at height z(t), the quadratic through the three
    heights: a surface of revolution. V = pi int r^2 z' dt, the wall 2 pi int r sqrt(r'^2 + z'^2) dt,
    integrated here by Gauss-Legendre quadrature (exact for the volume's polynomial)."""
    (r0, r1, r2), (z0, z1, z2), pre, curve = p["radii"], p["heights"], p["prefix"], p["curve"]

    def quad(a, b, c):  # the quadratic through (0, a), (1/2, b), (1, c), and its derivative
        return (lambda t: a * (2 * t - 1) * (t - 1) - 4 * b * t * (t - 1) + c * t * (2 * t - 1),
                lambda t: a * (4 * t - 3) - 4 * b * (2 * t - 1) + c * (4 * t - 1))
    r, dr = quad(r0, r1, r2)
    _, dz = quad(z0, z1, z2)
    nodes = [(0.5 + 0.5 * x, 0.5 * w) for x, w in _gauss_legendre(40)]
    pieces = 64
    vol = wall = 0.0
    for k in range(pieces):
        for x, w in nodes:
            t = (k + x) / pieces
            vol += w / pieces * PI * r(t) ** 2 * dz(t)
            wall += w / pieces * 2 * PI * r(t) * math.hypot(dr(t), dz(t))
    faces = {f"{pre}/start": PI * r0 * r0, f"{pre}/end": PI * r2 * r2, f"{pre}/side/{curve}": wall}
    return {"volume": vol, "faces": faces, "bbox": p["bbox"]}


def _gauss_legendre(n):
    """Nodes and weights on [-1, 1] by Newton's method on the Legendre polynomial."""
    out = []
    for i in range(1, n + 1):
        x = math.cos(PI * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        out.append((x, 2 / ((1 - x * x) * dp * dp)))
    return out


def plate_hole_lines(p):
    """Stage 5b fixture b8_hole_patterns, meshed in stage 5c: a plate w x h x t (corner at the origin) with a
    through hole of diameter D at ``origin``, repeated by linear patterns (``lines``: axis "x" or "y" and a
    count, each of the original hole at ``spacing``). Patterns that repeat the same positions cut nothing
    more, so the holes are the distinct centres: V = w h t - n_distinct pi r^2 t."""
    w, h, t, r, (x0, y0), sp = p["width"], p["height"], p["thickness"], p["diameter"] / 2, p["origin"], p["spacing"]
    centres = {(round(x0, 9), round(y0, 9))}
    for axis, count in p["lines"]:
        for k in range(1, count):
            centres.add((round(x0 + (k * sp if axis == "x" else 0), 9), round(y0 + (k * sp if axis == "y" else 0), 9)))
    return {"volume": w * h * t - len(centres) * PI * r * r * t, "holes": len(centres), "bbox": [0, 0, 0, w, h, t]}


def slot_slab(p):
    """Stage 5b: a slab L (x) x w (y) x t (z) with a slot sw (y) x st (z) cut through it along x, repeated
    by a linear pattern along y: the cross-section left is w t - n sw st; every slot wall is parallel to x."""
    L, w, t, sw, st, n, pre = p["length"], p["width"], p["thickness"], p["slot_width"], p["slot_height"], p["count"], p["prefix"]
    A = w * t - n * sw * st
    return {"volume": L * A, "bbox": [0, 0, 0, L, w, t], "section": A}


def revolve_groove(p):
    """Stage 5d: a cylinder of radius R and height H about its axis with a ring groove of semicircular
    section, radius a, centred on the wall at height zc: the profile (0, 0) (R, 0) (R, zc - a), an arc of
    radius a about (R, zc) bulging toward the axis, (R, zc + a) (R, H) (0, H), revolved. Pappus: the
    groove takes the half disc pi a^2 / 2 whose centroid lies 4a / (3 pi) inside the wall, so
    V = pi R^2 H - 2 pi (R - 4a / (3 pi)) pi a^2 / 2 = pi R^2 H - pi^2 a^2 R + 4 pi a^3 / 3; its face (a
    part of a torus, major radius R, minor a) is the arc pi a whose centroid lies 2a / pi inside the wall:
    2 pi (R - 2a / pi) pi a = 2 pi^2 a R - 4 pi a^2; the two walls 2 pi R (zc - a) and 2 pi R (H - zc - a);
    the caps pi R^2."""
    R, H, a, zc, pre = p["radius"], p["height"], p["groove_radius"], p["groove_height"], p["prefix"]
    faces = {f"{pre}/side/bottom": PI * R * R, f"{pre}/side/top": PI * R * R,
             f"{pre}/side/lower": 2 * PI * R * (zc - a), f"{pre}/side/upper": 2 * PI * R * (H - zc - a),
             f"{pre}/side/groove": 2 * PI * PI * a * R - 4 * PI * a * a}
    V = PI * R * R * H - PI * PI * a * a * R + 4 * PI * a ** 3 / 3
    return {"volume": V, "faces": faces, "bbox": [-R, 0, -R, R, H, R]}


def loft_skin_squares(p):
    """Stage 5d: a loft through three centred squares of half-widths w0, w1, w2 at heights z0, z1, z2 on one
    axis, skinned by interpolation of degree 2 with the middle section at parameter 1/2 (as
    loft_skin_circles; the squares' nets, two points per side, correspond corner to corner). The section
    at parameter t is the square of half-width w(t), the quadratic through the three, at height z(t):
    each side is the surface x = w(t), y = (2u - 1) w(t), z = z(t), so V = int (2 w)^2 z' dt and each side's
    area int 2 w sqrt(w'^2 + z'^2) dt (the cross product of (0, 2w, 0) and (w', (2u - 1) w', z')), by
    Gauss-Legendre quadrature (exact for the volume's polynomial)."""
    (w0, w1, w2), (z0, z1, z2), pre, lines = p["half_widths"], p["heights"], p["prefix"], p["lines"]

    def quad(a, b, c):
        return (lambda t: a * (2 * t - 1) * (t - 1) - 4 * b * t * (t - 1) + c * t * (2 * t - 1),
                lambda t: a * (4 * t - 3) - 4 * b * (2 * t - 1) + c * (4 * t - 1))
    w, dw = quad(w0, w1, w2)
    _, dz = quad(z0, z1, z2)
    nodes = [(0.5 + 0.5 * x, 0.5 * g) for x, g in _gauss_legendre(40)]
    pieces = 64
    vol = side = 0.0
    for k in range(pieces):
        for x, g in nodes:
            t = (k + x) / pieces
            vol += g / pieces * 4 * w(t) ** 2 * dz(t)
            side += g / pieces * 2 * w(t) * math.hypot(dw(t), dz(t))
    faces = {f"{pre}/start": 4 * w0 * w0, f"{pre}/end": 4 * w2 * w2}
    faces.update({f"{pre}/side/{line}": side for line in lines})
    return {"volume": vol, "faces": faces, "bbox": p["bbox"]}


def ball_cup(p):
    """Stage 5d: two bodies in contact on a sphere: a hemisphere of radius r (its flat face on the
    revolve's axis plane) seated in a cup, a cylinder of radius R and height H with that hemisphere taken
    out. V_ball = 2 pi r^3 / 3, V_cup = pi R^2 H - 2 pi r^3 / 3; ``bodies`` gives each body's volume."""
    r, R, H = p["radius"], p["cup_radius"], p["cup_height"]
    ball = 2 * PI * r ** 3 / 3
    cup = PI * R * R * H - ball
    return {"volume": ball + cup, "bodies": {p["ball"]: ball, p["cup"]: cup}, "bbox": [-R, 0, -R, R, H, R]}


def spherical_shell(p):
    """Stage 5d: the stage 4 shell between concentric spheres of radii r and R (a half annulus revolved about
    its axis): V = 4 pi (R^3 - r^3) / 3, the box the outer sphere's."""
    R, r = p["outer"], p["inner"]
    return {"volume": 4 * PI * (R ** 3 - r ** 3) / 3, "bbox": [-R, -R, -R, R, R, R]}


def spindle_torus(p):
    """Open-cases piece of stage 5 (2026-12-18): a spindle torus, the disc of radius r about (R, 0), R < r, cut by
    the axis and its part x >= 0 revolved about y: one face, the part of the torus (major R, minor r) the arc
    x = R + r cos t, y = r sin t, |t| <= t0 = acos(-R / r) sweeps. By Pappus on the arc,
    A = 2 pi int (R + r cos t) r dt = 2 pi r (2 R t0 + 2 r sin t0); by Pappus on the region,
    V = 2 pi (pi r^2 R - int_{-r}^{-R} (R + u) 2 sqrt(r^2 - u^2) du), the disc's first moment less the cut
    segment's, the integral in closed form F(-R) - F(-r) with
    F(u) = R (u sqrt(r^2 - u^2) + r^2 asin(u / r)) - 2 (r^2 - u^2)^(3/2) / 3. The box: |x|, |z| <= R + r,
    |y| <= r."""
    R, r, pre, rim = p["major"], p["minor"], p["prefix"], p["rim"]
    assert 0 < R < r
    t0 = math.acos(-R / r)

    def F(u):
        return R * (u * math.sqrt(r * r - u * u) + r * r * math.asin(u / r)) - 2 * (r * r - u * u) ** 1.5 / 3
    V = 2 * PI * (PI * r * r * R - (F(-R) - F(-r)))
    A = 2 * PI * r * (2 * R * t0 + 2 * r * math.sin(t0))
    return {"volume": V, "faces": {f"{pre}/side/{rim}": A}, "bbox": [-(R + r), -r, -(R + r), R + r, r, R + r]}


def spindle_lemon(p):
    """Open-cases piece of stage 5 (2026-12-18): the inner part of the spindle torus R < r, the disc of radius r
    about (-R, 0) cut by the axis and its part x >= 0 revolved about y (a lemon; the kernel makes its one face a
    B-spline). The arc x = -R + r cos t, |t| <= t1 = acos(R / r), sweeps A = 2 pi r (2 r sin t1 - 2 R t1) by Pappus;
    the region V = 2 pi int_R^r (u - R) 2 sqrt(r^2 - u^2) du, its first moment about the axis, in closed form
    G(r) - G(R) with G(u) = -2 (r^2 - u^2)^(3/2) / 3 - R (u sqrt(r^2 - u^2) + r^2 asin(u / r)). The box:
    |x|, |z| <= r - R, |y| <= sqrt(r^2 - R^2)."""
    R, r, pre, rim = p["major"], p["minor"], p["prefix"], p["rim"]
    assert 0 < R < r
    t1 = math.acos(R / r)

    def G(u):
        return -2 * (r * r - u * u) ** 1.5 / 3 - R * (u * math.sqrt(r * r - u * u) + r * r * math.asin(u / r))
    V = 2 * PI * (G(r) - G(R))
    A = 2 * PI * r * (2 * r * math.sin(t1) - 2 * R * t1)
    a, b = r - R, math.sqrt(r * r - R * R)
    return {"volume": V, "faces": {f"{pre}/side/{rim}": A}, "bbox": [-a, -b, -a, a, b, a]}


def torus_ring(p):
    """Open-cases piece of stage 5: a whole ring torus about y, major radius R > r: V = 2 pi^2 R r^2,
    A = 4 pi^2 R r (Pappus), the box |x|, |z| <= R + r, |y| <= r."""
    R, r = p["major"], p["minor"]
    assert R > r > 0
    return {"volume": 2 * PI * PI * R * r * r, "area": 4 * PI * PI * R * r,
            "bbox": [-(R + r), -r, -(R + r), R + r, r, R + r]}


def ball(p):
    """Open-cases piece of stage 5: a whole sphere of radius r about the origin, whatever its axis:
    V = 4 pi r^3 / 3, A = 4 pi r^2, the box [-r, r]^3."""
    r = p["radius"]
    return {"volume": 4 * PI * r ** 3 / 3, "area": 4 * PI * r * r, "bbox": [-r, -r, -r, r, r, r]}


SHAPES = {f.__name__: f for f in (box, box_edges, plate_hole, plate_hole_fillet, plate_hole_deleted, box_offset,
                                  tilted_box, rounded_box, grooved, imported_box, imported_box_edges, imported_box_offset,
                                  shell_box, shell_imported_box, shell_cylinder, fins, plate_holes_circular, boss_mirror, draft_box,
                                  draft_cylinder, slot_slab, hourglass, sweep_tube, sweep_helix,
                                  loft_ruled, loft_wedge, loft_skin_circles, plate_hole_lines,
                                  revolve_groove, loft_skin_squares, ball_cup, spherical_shell, spindle_torus,
                                  spindle_lemon, torus_ring, ball)}


DEFAULT_CURVE_TOLERANCE_MM = 0.1  # version 9 section 7: the worker samples curved faces to this without one


def cone_bounds(r_small, r_large, height, h, tol=None, rims=None):
    """Stage 5c: the bounds a cone frustum face's sampling must meet, derived from the contract's rules
    (version 7 section 8 lattice, version 8 section 7 on cones) and the geometry alone, with no measured
    value. Inputs: the face's end radii and axial height (mm), the run's size h and optional
    curve_tolerance_mm (none means the worker's default, 0.1 mm, version 9 section 7), and ``rims``, the
    radii of its boundary circles (default both ends).

    Assumptions:
    1. Every triangle side of the face is at most h (v7 section 8: no edge longer than the size; the
       sampler halves every curved side longer than the size, and the mesher's measurements put the longest
       side at 1.000 h on frustums, necks and pins at h = 2 and 1, with and without a tolerance).
    2. Every sample point lies on the exact surface (locked facets, v6 section 8).
    3. A tolerance, when given, is met by the sampler: no triangle lies farther from the surface.
    4. Every triangle's smallest angle is at least 15 degrees (the mesher's sampler check; measured
       16.0 at the least). Used by the boundary term only.
    5. r_small > 0: a face that reaches the apex has rho_min = 0 and is sampled by the version 6 rules,
       outside these bounds (refused here).

    (a) Deviation. A side is a geodesic of the cone, a curve whose curvature is the surface's normal
    curvature along it, at most 1/rho_min (rho_min = r_small / cos(alpha), alpha the half angle). A curve
    of length l and curvature at most k lies within (1 - cos(k l / 2)) / k <= k l^2 / 8 of its chord
    (Schur's comparison), and a flat triangle with its corners on a surface curved in one direction is
    within the largest of its sides' sagittas (the linear interpolant's error of k x^2 / 2 is
    k Var(x) / 2 <= k (range of x)^2 / 8). So the cap is d = min(h^2 / (8 rho_min), tol), tol the
    curve tolerance or, without one, the worker's default of 0.1 mm.

    (b) Area, in two parts.
    - interior, from the deviation itself: over a triangle the surface is the graph of
      e = k x^2 / 2 less its linear interpolant, x across the generators and k <= 1/rho_min; with d the
      largest e on the triangle, max |e'|^2 = 2 k d (on an interval of length l: d = k l^2 / 8 and
      max |e'| = k l / 2), and the area lost, the integral of |grad e|^2 / 2, is at most A k d <= A d /
      rho_min. This holds for the deviation a face reports as well as for the cap, needs no side length
      and no angle, and is the current chord rule's term, with no further margin.
    - boundary: a frustum's rims are arcs in the developed plane with geodesic curvature sin(alpha) / r;
      the region between such an arc and its chords of length c is outside every developed triangle,
      (2/3) c s per chord with s = c^2 sin(alpha) / (8 r) to first order, (pi/6) c^2 sin(alpha) over the
      whole circle. Each rim's chord follows its own spacing: c^2 <= min(h^2, 8 rho_c tol), rho_c =
      r_c / cos(alpha) (tol the default 0.1 mm without one). So the boundary term is
      (pi/6) sin(alpha) sum over the rims of min(h^2, 8 rho_c tol), in mm2, the same for any deviation.
      A cylinder (alpha = 0) has none, which is why the current rule held on cylinders.
    So |A - A_mesh| <= d A / rho_min + boundary_mm2, d the face's deviation: ``area_cap_mm2`` at the cap.

    Range. Both hold to first order in the sampling size over rho_min: applied only where the cap is at
    most rho_min / 8, the sagitta of a side as long as rho_min (``first_order``); outside it they are
    reported but not to be applied.
    """
    if r_small <= 0:
        raise ValueError("a face that reaches the apex (r_small = 0) is outside these bounds")
    tol = DEFAULT_CURVE_TOLERANCE_MM if tol is None else tol
    alpha = math.atan2(r_large - r_small, height)  # the half angle, from the axis
    cos_a, sin_a = math.cos(alpha), math.sin(alpha)
    rho_min = r_small / cos_a
    slant = math.hypot(height, r_large - r_small)
    area = PI * (r_small + r_large) * slant
    cap = min(tol, h * h / (8 * rho_min))
    chords = [min(h * h, 8 * r / cos_a * tol) for r in (rims or (r_small, r_large))]
    boundary = PI / 6 * sin_a * sum(chords)
    interior = area / rho_min
    return {"rho_min": rho_min, "alpha": alpha, "area": area, "deviation_cap_mm": cap,
            "first_order": cap <= rho_min / 8, "interior": interior, "boundary_mm2": boundary,
            "area_cap_mm2": cap * interior + boundary}


def measure(spec):
    return SHAPES[spec["shape"]](spec["params"])


def chord(spec):
    """Each face's chord factor (tolerances.chord, as stage 4's chord_area_per_sag_mm): a curved face's
    area over its smallest radius of curvature, a planar face's curved edge length; faces with neither
    have none (the planar tolerance holds them). ``unreferenced`` is that of the faces without a source."""
    p, shape = spec["params"], spec["shape"]
    m = measure(spec)
    out = {}
    pre = p.get("prefix")
    if shape == "box_edges" and p["kind"] == "fillet":
        r = p["size"]
        for entry in p["edges"]:
            out[f"{p['feature']}/round/{entry}"] = m["faces"][f"{p['feature']}/round/{entry}"] / r
        for cap in ("start", "end"):
            out[f"{pre}/{cap}"] = len(p["edges"]) * PI * r / 2
    elif shape in ("plate_hole", "plate_hole_fillet"):
        R = p["diameter"] / 2
        out[p["wall"]] = m["faces"][p["wall"]] / R
        out[f"{pre}/start"] = 2 * PI * R
        out[f"{pre}/end"] = 2 * PI * R
        if shape == "plate_hole_fillet":
            r = p["radius"]
            out[f"{p['feature']}/round/{p['edge']}"] = m["faces"][f"{p['feature']}/round/{p['edge']}"] / r
            out[f"{pre}/end"] = 2 * PI * (R + r)
    elif shape == "grooved":
        R, n, r = 5.0, p["faces"], p.get("top_fillet", 0.0)
        out[f"{pre}/face/{n['core']}"] = m["faces"][f"{pre}/face/{n['core']}"] / 3
        out[f"{pre}/face/{n['wall']}"] = sum(m["groups"][f"{pre}/face/{n['wall']}"]) / R
        out[f"{pre}/face/{n['bottom']}"] = 2 * PI * R
        out[f"{pre}/face/{n['top']}"] = 2 * PI * (R - r)
        out[f"{pre}/face/{n['floor']}"] = 2 * PI * (R + 3)
        out[f"{pre}/face/{n['ceiling']}"] = 2 * PI * (R + 3)
        if r:
            out[f"{p['feature']}/round/{p['edge']}"] = m["faces"][f"{p['feature']}/round/{p['edge']}"] / r
    elif shape == "rounded_box":
        r = p["radius"]
        for entry in p["edges"]:
            out[f"{p['feature']}/round/{entry}"] = m["faces"][f"{p['feature']}/round/{entry}"] / r
        out["unreferenced"] = m["unreferenced"] / r
    elif shape == "shell_cylinder":
        R, t, sh, rim = p["radius"], p["thickness"], p["shell"], p["rim"]
        r, tail = R - t, pre.split("/", 1)[1]
        out[f"{pre}/side/{rim}"] = m["faces"][f"{pre}/side/{rim}"] / R
        out[f"{sh}/inner/{tail}/side/{rim}"] = m["faces"][f"{sh}/inner/{tail}/side/{rim}"] / r
        for c in ("start", "end"):
            if c not in p["open"]:
                out[f"{pre}/{c}"] = 2 * PI * R
                out[f"{sh}/inner/{tail}/{c}"] = 2 * PI * r
        out["unreferenced"] = len(p["open"]) * 2 * PI * (R + r)  # each rim: the two circles that bound it
    elif shape == "plate_holes_circular":
        r, n, wall, pat = p["diameter"] / 2, p["count"], p["wall"], p["pattern"]
        tail = wall.split("/", 1)[1]
        for k in range(n):
            name = wall if k == 0 else f"{pat}/{k}/{tail}"
            out[name] = m["faces"][name] / r
        out[f"{pre}/start"] = out[f"{pre}/end"] = n * 2 * PI * r
    elif shape == "hourglass":
        # a cone's smallest radius of curvature is at its neck: r / cos(alpha), cos(alpha) = h / s
        R1, r, R2, h1, h2 = p["r_bottom"], p["r_neck"], p["r_top"], p["h_lower"], p["h_upper"]
        for name, R, h in (("lower", R1, h1), ("upper", R2, h2)):
            s_ = math.hypot(h, R - r)
            out[f"{pre}/side/{name}"] = m["faces"][f"{pre}/side/{name}"] / (r * s_ / h)
        out[f"{pre}/side/bottom"] = 2 * PI * R1
        out[f"{pre}/side/top"] = 2 * PI * R2
    elif shape == "draft_cylinder":
        # the cone's smallest radius of curvature is at its small end: r / cos(theta)
        R, H, tn, rim = p["radius"], p["height"], p["tan"], p["rim"]
        r = R - H * tn
        out[f"{pre}/side/{rim}"] = m["faces"][f"{pre}/side/{rim}"] / (r * math.sqrt(1 + tn * tn))
        out[f"{pre}/start"] = 2 * PI * R
        out[f"{pre}/end"] = 2 * PI * r
    elif shape == "sweep_tube" and "groups" not in m:
        # one wall: a cylinder (radius r) or a torus band, whose smallest radius of curvature is the tube's r
        # while the bend leaves R - r >= r (the inner side's other principal radius is (R - r) / 1 there)
        r = p["radius"]
        rho = min([r] + [seg[1] - r for seg in p["segments"] if seg[0] == "arc"])
        out[f"{pre}/side/{p['curve']}"] = m["faces"][f"{pre}/side/{p['curve']}"] / rho
        out[f"{pre}/start"] = out[f"{pre}/end"] = 2 * PI * r
    elif shape == "loft_ruled" and p["kind"] == "circle":
        # the caps' circles only: the free-form wall has no derived bound (doubly curved, no basis yet)
        out[f"{pre}/start"], out[f"{pre}/end"] = 2 * PI * p["a"], 2 * PI * p["b"]
    elif shape == "loft_skin_circles":
        out[f"{pre}/start"], out[f"{pre}/end"] = 2 * PI * p["radii"][0], 2 * PI * p["radii"][-1]
    elif shape == "revolve_groove":
        # the cylinder walls by A / R and the caps by their rim 2 pi R; the groove (a torus face whose rims
        # are parallels, not geodesics) has no derived bound
        R = p["radius"]
        for wall in ("lower", "upper"):
            out[f"{pre}/side/{wall}"] = m["faces"][f"{pre}/side/{wall}"] / R
        out[f"{pre}/side/bottom"] = out[f"{pre}/side/top"] = 2 * PI * R
    return out


# ---- heat closed forms, parameters in SI units ---------------------------------------------------

def slab_rate(p):
    """Plane wall: Q = k A dT / L (W)."""
    return p["k"] * p["area"] * p["dT"] / p["L"]


def convection_slab_rate(p):
    """Plane wall, fixed T1 on one face, convection h to T_amb on the other: Q = (T1 - T_amb) / (L/(kA) + 1/(hA))."""
    return (p["T1"] - p["T_amb"]) / (p["L"] / (p["k"] * p["area"]) + 1 / (p["h"] * p["area"]))


def cylinder_wall_rate(p):
    """Q = 2 pi k L dT / ln(r2/r1) (W), heat from the inner wall at T1 to the outer at T2."""
    return 2 * PI * p["k"] * p["L"] * (p["T1"] - p["T2"]) / math.log(p["r2"] / p["r1"])


FORMULAS = {f.__name__: f for f in (slab_rate, convection_slab_rate, cylinder_wall_rate)}


def evaluate(name, params):
    return FORMULAS[name](params)
