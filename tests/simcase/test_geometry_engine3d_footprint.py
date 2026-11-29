# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Stage 5, slice 5b: footprint layers beside other features, on the meshloom route.

A footprint layer of a ``layers`` feature that stands beside other features is a later-wins stack of
vertical prisms over the layer's exact z range, at the ``layers`` feature's place in list order: one
prism over the domain's x-y extent for the footprint's background, then one per footprint feature in
the footprint's own order, each with the layer's ``map`` (or the footprint's own material; null is
void). Later-wins over the stack equals the footprint's own 2D later-wins arrangement, so the slab
equals the extruder's region x layer table.

Pre-registered (coordinator, 2026-11-29; fixed before implementation):
- G1-L: 200 seeded later-wins sets (25 on pull requests, every eighth): one ``layers`` feature of 1-3
  layers, at least one a footprint layer; one 2d footprint component of 1-4 rect, trapezoid and
  polygon features, with a map that sometimes sends a region to null and sometimes merges two regions
  by material; 1-5 boxes and extrudes before and after the layers feature; 4 x 3 x 2 mm, 0.5 mm grid,
  h = 0.25 mm. A brute-force oracle shares no engine code: the last active entry in list order wins;
  a footprint layer answers with the footprint's own 2D later-wins (exact point in polygon, the last
  2D feature wins, else the background) through ``map``. (a) 0 tetrahedra whose exact centroid the
  oracle puts in another region; (b) relative region volume error <= 1e-12.
- G2 (0 violations) and G3 (V1 = 0, V2) on every G1-L mesh.
- G6: one document per new refusal (R1 a circle, R1 a path with an arc, R2 a segment, R3 finalize
  "imprint"): code, path and every name in the message.
- S1: slice 1's 25 seeds and E1 keep main's complex and hand-off SHA-256 (test_geometry_engine3d_curved);
  G4 and P1 keep the lone-layers mesh (test_geometry_engine3d); the 25 pull-request G1-P seeds keep the
  complex and hand-off SHA-256 recorded on slice 2's code before this slice
  (``geometry3d_slice2_digests.json``, here).
- E-L (gated): a lone stack of footprint layers whose regions map to one material per layer is E1's
  layered slab; on the extrude route and through meshloom, against ``refsol.thermal3d.layered_slab``:
  max nodal |T_h - T| <= 1e-10 and top heat-rate relative error <= 1e-9. Solved with
  ``galerkin.thermal3d.solve_steady_heat_3d`` as P1 is (``thermal.steady3d`` refuses footprint layers on
  the extrude route).
- E-L2 (reported only): a footprint with two materials in one layer, alone: the top heat rates of the
  two routes at three sizes, their relative difference and whether it shrinks.
"""

import json
import math
import os
import random
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import test_geometry_engine3d as s1  # noqa: E402
import test_geometry_engine3d_curved as curved  # noqa: E402
import test_geometry_engine3d_extrude as ex  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402
from simcase.geometry_engine3d import build_mesh3d  # noqa: E402

PM = 10 ** 12
FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
G1L_SEEDS = list(range(200)) if FULL else list(range(0, 200, 8))
SLICE2_DIGESTS = Path(__file__).with_name("geometry3d_slice2_digests.json")
GRID = (4, 3, 2)                                  # mm; profiles on a 0.5 mm grid
DOMAIN_PARTS = ["domain.y0", "domain.x1", "domain.y1", "domain.x0"]
PROFILE_PARTS_2D = ["bottom", "right", "top", "left"]      # a rect or trapezoid in 2D, edge by edge


# ----------------------------------------------------------------------------- documents

def _plan(features, background="pbg", *, finalize=None, domain=(0, GRID[0], 0, GRID[1]), unit="mm"):
    comp = {"dimension": "2d", "length_unit": unit, "depth": None,
            "domain": dict(zip(("xmin", "xmax", "ymin", "ymax"), domain)),
            "background": {"material": background}, "features": features}
    if finalize:
        comp["finalize"] = finalize
    return comp


def fdoc(features, plan, *, background="bg", size="0.25 mm", domain=(0, GRID[0], 0, GRID[1], 0, GRID[2]),
         unit="mm"):
    d = s1.doc(features, unit=unit, domain=domain, background=background, size=size)
    d["geometry"]["components"]["fp"] = plan
    return d


# ----------------------------------------------------------------------------- the oracle

class Entry:
    """A box, extrude or slab layer: one prism (exact metres and the H1 metre doubles)."""

    def __init__(self, prism):
        self.p = prism
        self.z, self.rz = prism.z, prism.rz
        self.polys = [prism.poly]

    def answer(self, q, rounded):
        return (self.p.region, self.p.material) if self.p.contains(q, rounded) else None


class FootLayer:
    """A footprint layer: over its z range, the footprint's own 2D later-wins through ``map``."""

    def __init__(self, z, feats, background, box):
        self.z = z
        self.rz = tuple(Fraction(float(v)) for v in z)
        self.feats = feats                      # [(poly, rpoly, region, material)] in footprint order
        self.background = background            # (region, material)
        self.polys = [box] + [f[0] for f in feats]

    def answer(self, q, rounded):
        z0, z1 = self.rz if rounded else self.z
        if not z0 <= q[2] <= z1:
            return None
        for poly, rpoly, region, material in reversed(self.feats):
            if ex._in_polygon(q[0], q[1], rpoly if rounded else poly):
                return region, material
        return self.background


def _cell(material, region):
    """A layer cell's (region, material): the explicit region, else the material (void: None)."""
    return (region or material, material) if material is not None else ("void", None)


def entries_of(d):
    """The oracle's entries of the 3d component "c", in list order, and its background material."""
    comp = d["geometry"]["components"]["c"]
    plans = d["geometry"]["components"]
    unit, dom = comp["length_unit"], comp["domain"]
    s = ex._TO_M[unit]
    box = [(ex._q(dom["xmin"]) * s, ex._q(dom["ymin"]) * s), (ex._q(dom["xmax"]) * s, ex._q(dom["ymin"]) * s),
           (ex._q(dom["xmax"]) * s, ex._q(dom["ymax"]) * s), (ex._q(dom["xmin"]) * s, ex._q(dom["ymax"]) * s)]
    out, names = [], {}
    for f in comp["features"]:
        if f["type"] != "layers":
            p = ex.prisms_of({**comp, "features": [f]})[0]
            out.append(Entry(p))
            continue
        z = ex._q(f["z0"])
        for lay in f["layers"]:
            z1 = z + ex._q(lay["thickness"])
            lid = f"{f['name']}.{lay['name']}"
            if "footprint" not in lay:
                region = lay.get("region") or lay["material"]
                p = ex.Prism(lid, region, lay["material"],
                             [(dom["xmin"], dom["ymin"]), (dom["xmax"], dom["ymin"]), (dom["xmax"], dom["ymax"]),
                              (dom["xmin"], dom["ymax"])], DOMAIN_PARTS, (z, z1), kind="slab",
                             caps=("bottom", "top"), unit=unit)
                out.append(Entry(p))
            else:
                plan = plans[lay["footprint"]]
                fs = ex._TO_M[plan["length_unit"]]
                mp = lay.get("map") or {}

                def mapped(region, own):
                    v = mp.get(region, own)
                    if isinstance(v, dict):
                        return _cell(v.get("material"), v.get("region"))
                    return _cell(v, None)

                feats = []
                for g in plan["features"]:
                    pts, parts = _profile2d(g)
                    poly = [(x * fs, y * fs) for x, y in pts]
                    rpoly = [(Fraction(float(x)), Fraction(float(y))) for x, y in poly]
                    region, material = mapped(g.get("region") or g["name"], g["material"])
                    feats.append((poly, rpoly, region, material))
                    names[f"{lid}.{g['name']}"] = (poly, parts, (z * s, z1 * s))
                bgm = plan["background"]["material"]
                background = mapped("background", bgm) if bgm is not None else ("void", None)
                out.append(FootLayer((z * s, z1 * s), feats, background, box))
                names[lid] = ("layer", (z * s, z1 * s))
            z = z1
    return out, comp["background"]["material"], names


def _profile2d(g):
    """(points, 2D part names) of a rect, trapezoid or polygon footprint feature."""
    if g["type"] in ("rect", "trapezoid"):
        pts, _ = ex._profile(g)
        return pts, PROFILE_PARTS_2D
    return ex._profile(g)


def oracle(entries, background, q, rounded=True):
    for e in reversed(entries):
        r = e.answer(q, rounded)
        if r is not None:
            return r
    return "background", background


def oracle_volumes(d, entries, background) -> dict:
    """Exact region volumes (m^3) of the non-void regions, by a trapezoidal sweep of every slab."""
    dom = ex._domain_m(d["geometry"]["components"]["c"])
    X0, X1, Y0, Y1, Z0, Z1 = (dom[k] for k in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"))
    levels = sorted({Z0, Z1} | {min(max(z, Z0), Z1) for e in entries for z in e.z})
    box = [(X0, Y0), (X1, Y0), (X1, Y1), (X0, Y1)]
    out: dict = {}
    for za, zb in zip(levels, levels[1:]):
        zm = (za + zb) / 2
        active = [e for e in entries if e.z[0] <= za and e.z[1] >= zb]
        edges = []
        for poly in [box] + [p for e in active for p in e.polys]:
            n = len(poly)
            for i in range(n):
                a, b = poly[i], poly[(i + 1) % n]
                if a[0] != b[0]:
                    edges.append((a, b) if a[0] < b[0] else (b, a))
        xs = {X0, X1} | {p[0] for e in edges for p in e}
        for i, (a, b) in enumerate(edges):
            for c, dd in edges[i + 1:]:
                den = (b[0] - a[0]) * (dd[1] - c[1]) - (b[1] - a[1]) * (dd[0] - c[0])
                if den == 0:
                    continue
                t = ((c[0] - a[0]) * (dd[1] - c[1]) - (c[1] - a[1]) * (dd[0] - c[0])) / den
                u = ((c[0] - a[0]) * (b[1] - a[1]) - (c[1] - a[1]) * (b[0] - a[0])) / den
                if 0 <= t <= 1 and 0 <= u <= 1:
                    xs.add(a[0] + t * (b[0] - a[0]))
        xs = sorted(x for x in xs if X0 <= x <= X1)
        for xa, xb in zip(xs, xs[1:]):
            xm = (xa + xb) / 2

            def y_at(e, x):
                (x0, y0), (x1, y1) = e
                return y0 + (x - x0) * (y1 - y0) / (x1 - x0)

            span = sorted({(y_at(e, xm), y_at(e, xa), y_at(e, xb)) for e in edges if e[0][0] <= xa and e[1][0] >= xb})
            span = [s_ for s_ in span if Y0 <= s_[0] <= Y1]
            for lo, hi in zip(span, span[1:]):
                region, material = oracle(entries, background, (xm, (lo[0] + hi[0]) / 2, zm), rounded=False)
                if material is None:
                    continue
                area = (xb - xa) * ((hi[1] - lo[1]) + (hi[2] - lo[2])) / 2
                out[region] = out.get(region, 0) + area * (zb - za)
    return {k: v for k, v in out.items() if v > 0}


def g1_metrics(result, d, entries, background):
    m = result.mesh
    wrong = 0
    for t, row in enumerate(m.tets.tolist()):
        cen = [sum(Fraction(float(m.nodes[v][i])) for v in row) / 4 for i in range(3)]
        region, material = oracle(entries, background, cen)
        if material is None or region != m.region_names[m.regions[t]]:
            wrong += 1
    p = m.nodes[m.tets]
    vol = np.abs(np.einsum("ti,ti->t", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))) / 6
    mesh_volume = {n: float(vol[m.regions == i].sum()) for i, n in enumerate(m.region_names)}
    exact = oracle_volumes(d, entries, background)
    assert set(mesh_volume) == set(exact), (sorted(mesh_volume), sorted(exact))
    worst = max(abs(mesh_volume[n] - float(v)) / float(v) for n, v in exact.items())
    return wrong, worst


# ----------------------------------------------------------------------------- G2

def surfaces(d, entries, names) -> dict:
    """Every provenance name's exact surface (metres), as ``test_geometry_engine3d_extrude.surfaces``,
    with a footprint layer's caps ``<id>.<layer>.bottom|top`` over the domain, its domain sides
    ``<id>.<layer>.domain.<side>`` and its features' sides ``<id>.<layer>.<feature>.<part>``."""
    comp = d["geometry"]["components"]["c"]
    out = ex.surfaces(comp, [e.p for e in entries if isinstance(e, Entry)])
    dom = ex._domain_m(comp)
    lo, hi = [dom["xmin"], dom["ymin"], dom["zmin"]], [dom["xmax"], dom["ymax"], dom["zmax"]]
    box = [(lo[0], lo[1]), (hi[0], lo[1]), (hi[0], hi[1]), (lo[0], hi[1])]
    for name, v in names.items():
        if v[0] == "layer":
            z = v[1]
            for cap, zz in zip(("bottom", "top"), z):
                out[f"{name}.{cap}"] = ("axis", 2, zz, ((lo[0], hi[0]), (lo[1], hi[1])), box)
            for a, axis in enumerate("xy"):
                other = (lo[1 - a], hi[1 - a])
                for e_, val in (("0", lo[a]), ("1", hi[a])):
                    out[f"{name}.domain.{axis}{e_}"] = ("axis", a, val, (other, z), None)
        else:
            poly, parts, z = v
            n = len(poly)
            for i, part in enumerate(parts):
                out[f"{name}.{part}"] = ("side", poly[i], poly[(i + 1) % n], z[0], z[1])
    return out


def g2_violations(result, d, S) -> int:
    """``test_geometry_engine3d_extrude.g2_violations`` with the surfaces given."""
    dom = ex._domain_m(d["geometry"]["components"]["c"])
    diag = math.sqrt(sum(float(dom[f"{a}max"] - dom[f"{a}min"]) ** 2 for a in "xyz"))
    tol = 1e-12 * diag
    m = result.mesh
    nodes = [[Fraction(float(c)) for c in row] for row in m.nodes.tolist()]
    cx = result.complex
    meshed = set(result.face_of_facet)
    bad = 0
    for face in cx.faces:
        if face.index not in meshed:
            continue
        loops = [[tuple(Fraction(c) / PM for c in p) for p in lp] for lp in face.loops]
        pts = [p for lp in loops for p in lp]
        on = {n for n, s in S.items() if ex._on(s, pts, loops=loops if face.axis == 2 else None)}
        bad += on != set(face.provenance)
    for name, faces in result.provenance_faces.items():
        s = ex._rounded(S[name])
        sloped = s[0] == "side" or (s[4] is not None and any(
            a[0] != b[0] and a[1] != b[1] for a, b in zip(s[4], s[4][1:] + s[4][:1])))
        for f in faces.tolist():
            bad += not ex._on(s, [nodes[v] for v in f], tol if sloped else 0)
    for name, faces in result.provenance_faces.items():
        p = m.nodes[faces]
        area = float(np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum() / 2)
        exact = sum(float(Fraction(f.area) / (PM * PM)) for f in cx.faces if name in f.provenance and f.index in meshed)
        bad += abs(area - exact) > 1e-12 * exact
    tagged = [tuple(sorted(f)) for t in m.tagged_faces for f in m.tagged_faces[t].tolist()]
    bad += len(tagged) - len(set(tagged))
    exterior = {tuple(sorted(f)) for fi, i in enumerate(result.face_of_facet) if cx.faces[i].exterior
                for f in result.facet_faces[fi].tolist()}
    bad += len(exterior ^ set(tagged))
    return bad


# ----------------------------------------------------------------------------- G1-L: the sets

def _feature2d(rng, half, name, corners):
    kind = rng.choice(["rect", "trapezoid", "polygon", "polygon"])
    if kind == "rect":
        x, y, w, h = half(0, GRID[0] - 1), half(0, GRID[1] - 1), half(1, 3), half(1, 2)
        g = {"type": "rect", "x": ex._num(x), "y": ex._num(y), "w": ex._num(w), "h": ex._num(h)}
        poly = [(x, y), (x + w, y), (x + w, y + h), (x, y + h)]
    elif kind == "trapezoid":
        cx, y, w, wt, h = half(1, 3), half(0, 2), half(1, 3), half(1, 3), half(1, 2)
        g = {"type": "trapezoid", "cx": ex._num(cx), "y": ex._num(y), "w": ex._num(w), "w_top": ex._num(wt),
             "h": ex._num(h)}
        poly = [(cx - w / 2, y), (cx + w / 2, y), (cx + wt / 2, y + h), (cx - wt / 2, y + h)]
    else:
        poly = None
        for _ in range(50):
            pts = [(half(0, GRID[0]), half(0, GRID[1])) for _ in range(rng.randint(3, 5))]
            if corners and rng.random() < 0.5:
                pts[0] = rng.choice(corners)
            poly = ex._star(rng, pts)
            if poly is not None:
                break
        if poly is None:
            poly = [(Fraction(1), Fraction(1)), (Fraction(2), Fraction(1)), (Fraction(1), Fraction(2))]
        g = {"type": "polygon", "points": [[ex._num(x), ex._num(y)] for x, y in poly]}
        if rng.random() < 0.3:
            g["edges"] = [f"s{j}" for j in range(len(poly))]
    g["name"] = name
    return g, poly


def _prism3d(rng, half, i, corners):
    kind = rng.choice(["box", "rect", "trapezoid", "polygon", "polygon"])
    zmin = rng.randint(0, GRID[2] - 1)
    zmax = rng.randint(zmin + 1, GRID[2])
    material = None if rng.random() < 0.15 else f"m{i}"
    if kind == "box":
        x0, y0 = half(0, GRID[0] - 1), half(0, GRID[1] - 1)
        x1, y1 = x0 + half(1, 3), y0 + half(1, 2)
        f = {"type": "box", "xmin": ex._num(x0), "xmax": ex._num(x1), "ymin": ex._num(y0), "ymax": ex._num(y1)}
        poly = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    else:                                 # a rect, trapezoid or polygon extrude (the profile's kind drawn anew)
        g, poly = _feature2d(rng, half, f"f{i}", corners)
        g.pop("name")
        f = {"type": "extrude", "profile": g}
    f.update({"name": f"f{i}", "material": material, "zmin": zmin, "zmax": zmax})
    return f, poly


def g1l_case(seed):
    rng = random.Random(50_000 + seed)
    half = lambda lo, hi: Fraction(rng.randint(2 * lo, 2 * hi), 2)  # noqa: E731
    corners = []
    # the footprint: 1-4 features, each its own region; two may share a material (merging by map)
    plan_feats = []
    for k in range(rng.randint(1, 4)):
        g, poly = _feature2d(rng, half, f"q{k}", corners)
        g["material"] = None if rng.random() < 0.1 else f"p{k}"
        plan_feats.append(g)
        corners += list(poly)
    plan_bg = None if rng.random() < 0.15 else "pbg"
    regions = [g["name"] for g in plan_feats] + (["background"] if plan_bg is not None else [])
    # the layers feature: 1-3 layers, at least one footprint layer, within z in [0, 2] mm
    z0 = rng.choice([0, 0.5])
    budget = Fraction(GRID[2]) - Fraction(str(z0))
    layers = []
    for j in range(rng.randint(1, 3)):
        t = rng.choice([Fraction(1, 2), Fraction(1)])
        if t > budget:
            break
        budget -= t
        if j == 0 or rng.random() < 0.6:
            mp = {}
            for r in regions:
                u = rng.random()
                if u < 0.15:
                    mp[r] = None
                elif u < 0.35:
                    mp[r] = f"L{j}a"                    # two regions mapped to one material merge
                elif u < 0.45:
                    mp[r] = {"material": f"L{j}b", "region": f"R{j}{r}"}
            lay = {"name": f"l{j}", "thickness": ex._num(t), "footprint": "fp"}
            if mp:
                lay["map"] = mp
        else:
            lay = {"name": f"l{j}", "thickness": ex._num(t), "material": f"s{j}"}
        layers.append(lay)
    stack = {"name": "stack", "type": "layers", "z0": z0, "layers": layers}
    # 1-5 boxes and extrudes before and after the layers feature
    feats = []
    n = rng.randint(1, 5)
    at = rng.randint(0, n)
    for i in range(n):
        if i == at:
            feats.append(stack)
        f, poly = _prism3d(rng, half, i, corners)
        feats.append(f)
        corners += list(poly)
    if at == n:
        feats.append(stack)
    background = None if seed % 2 else "bg"
    return feats, _plan(plan_feats, plan_bg), background


def g1l_doc(seed):
    feats, plan, background = g1l_case(seed)
    return fdoc(feats, plan, background=background), background


@pytest.mark.parametrize("seed", G1L_SEEDS)
def test_g1l_g2_g3_footprint_layers_beside_prisms_against_the_oracle(seed):
    d, background = g1l_doc(seed)
    entries, bg, names = entries_of(d)
    try:
        result = build_mesh3d(d, "c")
    except GeometryError as err:
        if "has nothing to mesh" in str(err):
            assert not oracle_volumes(d, entries, bg), f"seed {seed}: refused, but the oracle has volume"
            return
        raise
    wrong, worst = g1_metrics(result, d, entries, bg)
    assert wrong == 0, f"G1-L(a) seed {seed}: {wrong} tetrahedra in another region"
    assert worst <= 1e-12, f"G1-L(b) seed {seed}: relative volume error {worst:.3e}"
    assert g2_violations(result, d, surfaces(d, entries, names)) == 0, f"G2 seed {seed}"
    assert s1.v1_bad(result.mesh) == 0, f"G3 V1 seed {seed}"
    assert s1.check_v2(result)


def test_g1l_cases_cover_the_footprint_rules():
    """The sets hold what the pre-registration names: void and merged map entries, explicit regions,
    slab and footprint layers together, a void footprint background, prisms before and after."""
    seen = set()
    for seed in range(200):
        feats, plan, _ = g1l_case(seed)
        idx = [f["type"] for f in feats].index("layers")
        lays = feats[idx]["layers"]
        seen.add("before" if idx > 0 else "first")
        seen.add("after" if idx < len(feats) - 1 else "last")
        if plan["background"]["material"] is None:
            seen.add("void footprint background")
        for lay in lays:
            if "material" in lay:
                seen.add("slab layer")
            for v in (lay.get("map") or {}).values():
                seen.add("null" if v is None else "region" if isinstance(v, dict) else "merge")
        for t in {g["type"] for g in plan["features"]}:
            seen.add(t)
    assert {"before", "after", "void footprint background", "slab layer", "null", "region", "merge", "rect",
            "trapezoid", "polygon"} <= seen, seen


# ----------------------------------------------------------------------------- G6: the new refusals

BOX = {"name": "core", "type": "box", "xmin": 1, "xmax": 2, "ymin": 1, "ymax": 2, "zmin": 0, "zmax": 1,
       "material": "Cu"}
STACK = {"name": "stack", "type": "layers", "z0": 0, "layers": [{"name": "sub", "thickness": 1, "footprint": "fp"}]}
G6 = {
    "R1 circle": ([{"name": "via", "type": "circle", "cx": 2, "cy": 1.5, "r": 0.5, "material": "Cu"}], None,
                  "layers 'stack': footprint 'fp' has circle 'via'; beside other features a footprint layer takes "
                  "rect, trapezoid and polygon features only"),
    "R1 path with an arc": ([{"name": "lens", "type": "path", "start": [1, 1],
                              "segments": [{"line": [3, 1]}, {"arc": {"center": [3, 1.5], "to": [3, 2], "ccw": True}},
                                           {"line": [1, 2]}], "material": "Cu"}], None,
                            "layers 'stack': footprint 'fp' has path 'lens'; beside other features a footprint layer "
                            "takes rect, trapezoid and polygon features only"),
    "R2 segment": ([{"name": "cut", "type": "segment", "points": [[1, 1], [2, 2]]}], None,
                   "layers 'stack': footprint 'fp' has segment 'cut'; beside other features a footprint layer takes "
                   "no segments yet"),
    "R3 imprint": ([{"name": "pad", "type": "rect", "x": 1, "y": 1, "w": 1, "h": 1, "material": "Cu"}], "imprint",
                   "layers 'stack': footprint 'fp' uses finalize \"imprint\"; beside other features a footprint layer "
                   "takes \"later_wins\" only"),
}


@pytest.mark.parametrize("case", sorted(G6))
def test_g6_footprint_refusals_are_named(case):
    plan_feats, finalize, message = G6[case]
    d = fdoc([BOX, STACK], _plan(plan_feats, "FR4", finalize=finalize), size="0.5 mm")
    with pytest.raises(GeometryError) as err:
        build_mesh3d(d, "c")
    assert err.value.code == "E-3D-COMBINATION"
    assert err.value.path == "geometry.components.c.features[1]"
    assert str(err.value) == message



# A footprint stack beside a cylinder or sphere outside meshloom's builder shapes (slice 5's general route) is
# refused by name (coordinator, 2026-11-29); before the refusal a trapezoid footprint ended in an unnamed
# meshloom RegionError and a rect footprint meshed untested.
PAD = {"name": "pad", "type": "rect", "x": 0.5, "y": 0.5, "w": 1, "h": 1, "material": "Cu"}
TZ = {"name": "tz", "type": "trapezoid", "cx": 3, "y": 0.5, "w": 1, "w_top": 0.5, "h": 1, "material": "Cu"}
VIA = {"name": "via", "type": "cylinder", "cx": 2, "cy": 1.5, "r": 0.4, "zmin": 1, "zmax": 2, "material": "Cu"}
BALL = {"name": "ball", "type": "sphere", "cx": 2, "cy": 1.5, "cz": 1.5, "r": 0.4, "material": "Cu"}
CURVED = ("layers 'stack' has footprint layers; beside a cylinder or sphere that meshloom's builder shapes do not "
          "cover, a 3d component takes only boxes, slab layers and rect extrudes")
G6_CURVED = {
    "a rect footprint beside a cylinder": ([STACK, VIA], [PAD]),
    "a trapezoid footprint beside a cylinder": ([STACK, VIA], [TZ]),
    "a rect footprint beside a sphere": ([STACK, BALL], [PAD]),
    "a rect footprint after a sphere": ([BALL, STACK], [PAD]),
}


@pytest.mark.parametrize("case", sorted(G6_CURVED))
def test_g6_a_footprint_stack_beside_a_general_cylinder_or_sphere_is_refused_by_name(case):
    feats, plan_feats = G6_CURVED[case]
    with pytest.raises(GeometryError) as err:
        build_mesh3d(fdoc(feats, _plan(plan_feats)), "c")
    assert err.value.code == "E-3D-COMBINATION"
    assert err.value.path == f"geometry.components.c.features[{feats.index(STACK)}]"
    assert str(err.value) == CURVED


def test_the_same_footprint_stack_alone_still_meshes():
    for plan_feats in ([PAD], [TZ]):
        from simcase.geometry_document import layer_stack, parse
        from simcase.geometry_engine3d import _build
        d = fdoc([STACK], _plan(plan_feats))
        stack = layer_stack(parse(d), "c")              # the extrude route's table
        assert stack.table_for(["background", plan_feats[0]["name"]]) is not None
        entries, bg, _ = entries_of(d)                  # and the slice 5b stack through meshloom
        wrong, worst = g1_metrics(_build(d, "c", through_meshloom=True), d, entries, bg)
        assert wrong == 0 and worst <= 1e-12


def test_the_same_footprint_stack_beside_a_box_still_meshes():
    for plan_feats in ([PAD], [TZ]):
        d = fdoc([STACK, {**BOX, "zmin": 1, "zmax": 2}], _plan(plan_feats))
        entries, bg, _ = entries_of(d)
        wrong, worst = g1_metrics(build_mesh3d(d, "c"), d, entries, bg)
        assert wrong == 0 and worst <= 1e-12

def test_a_footprint_layer_beside_a_box_is_taken_with_its_names():
    """The stack's provenance: caps <id>.<layer>.bottom|top, the background's domain sides, a footprint
    feature's sides <id>.<layer>.<feature>.<part> (2D part names), cells named by the map."""
    plan = _plan([{"name": "pad", "type": "rect", "x": 2.5, "y": 0.5, "w": 1, "h": 1, "material": "Cu"}], "FR4")
    d = fdoc([BOX, STACK], plan, size="0.5 mm")
    result = build_mesh3d(d, "c")
    names = set(result.provenance_faces)
    assert {"stack.sub.pad.left", "stack.sub.pad.right", "stack.sub.pad.bottom", "stack.sub.pad.top",
            "stack.sub.top", "stack.sub.domain.x0"} <= names, sorted(names)
    assert set(result.mesh.region_names) == {"Cu", "FR4", "background"}   # the 3d background keeps its name
    entries, bg, fnames = entries_of(d)
    wrong, worst = g1_metrics(result, d, entries, bg)
    assert wrong == 0 and worst <= 1e-12
    assert g2_violations(result, d, surfaces(d, entries, fnames)) == 0
    assert s1.v1_bad(result.mesh) == 0 and s1.check_v2(result)


# ----------------------------------------------------------------------------- S1

@pytest.mark.parametrize("seed", list(range(0, 200, 8)))
def test_s1_g1p_complexes_and_hand_offs_are_unchanged(seed):
    from simcase.geometry_engine3d import _prepare
    recorded = json.loads(SLICE2_DIGESTS.read_text(encoding="utf-8"))
    cx, _, ho, _ = _prepare(ex.g1p_doc(seed)[0])
    assert {"complex": curved.complex_digest(cx), "handoff": curved.handoff_digest(ho)} == recorded[str(seed)]


# ----------------------------------------------------------------------------- E-L and E-L2

E_K = dict(s1.E1_K)                     # lower 1, core 0.01, upper 1 W/(m K) over z 0, 1, 1.5, 2.5 mm
PAD = {"name": "pad", "type": "rect", "x": 3, "y": 3, "w": 4, "h": 4, "material": "Cu"}


def _e_doc(maps, h_mm):
    plan = _plan([PAD], "FR4", domain=(0, 10, 0, 10))
    layers = [{"name": n, "thickness": t, "footprint": "fp", "map": m}
              for n, t, m in zip(E_K, (1, 0.5, 1), maps)]
    return fdoc([{"name": "stack", "type": "layers", "z0": 0, "layers": layers}], plan, background="air",
                size=f"{h_mm} mm", domain=(0, 10, 0, 10, 0, 2.5))


def _extrude_mesh(d, h_mm):
    """The extrude route of a lone footprint stack: the footprint meshed with its two regions, the
    table from ``layer_stack``."""
    from galerkin import from_mesher
    from meshine import Domain, box_sides, extrude, generate, rectangle
    from simcase.geometry_document import layer_stack, parse
    h = h_mm * 1e-3
    plate = Domain(size=h)
    plate.add_region("pad", rectangle(0.003, 0.003, 0.007, 0.007))
    plate.add_region("background", rectangle(0, 0, 0.01, 0.01), holes=[rectangle(0.003, 0.003, 0.007, 0.007)])
    footprint = generate(plate, box_sides(0, 0.01, 0, 0.01))
    stack = layer_stack(parse(d), "c")
    mesh = extrude(footprint, [float(Fraction(z, PM)) for z in stack.levels],
                   stack.table_for(footprint.region_names), size=h)
    return from_mesher(mesh)


def _routes(d, h_mm):
    from simcase.geometry_engine3d import _build
    return {"extrude": _extrude_mesh(d, h_mm), "meshloom": _build(d, "c", through_meshloom=True).mesh}


@pytest.mark.parametrize("h_mm", [0.8, 0.4])
def test_el_a_footprint_stack_of_one_material_per_layer_is_the_layered_slab(h_mm):
    maps = [{"pad": n, "background": n} for n in E_K]
    for route, mesh in _routes(_e_doc(maps, h_mm), h_mm).items():
        result, top = s1._solve(mesh, dict(E_K))
        exact = s1._exact(mesh.nodes)
        error = float(np.max(np.abs(result.temperature - exact.temperature)))
        rate = float(result.reaction_heat_rate[top].sum())
        expected = float(-exact.heat_flux[0, 2]) * 1e-4
        assert error <= 1e-10, f"E-L {route} h={h_mm}: max |T_h - T| = {error:.3e}"
        assert abs(rate - expected) <= 1e-9 * abs(expected), f"E-L {route} h={h_mm}: rate {rate!r} vs {expected!r}"


def test_el2_two_materials_in_one_layer_both_routes_reported():
    """Reported only: the core layer maps the pad to 'via' (k = 1) and the rest to 'core' (k = 0.01)."""
    kappa = {"lower": 1.0, "core": 0.01, "via": 1.0, "upper": 1.0}
    maps = [{"pad": "lower", "background": "lower"}, {"pad": "via", "background": "core"},
            {"pad": "upper", "background": "upper"}]
    rows = []
    for h_mm in (0.8, 0.6, 0.4):
        rates = {}
        for route, mesh in _routes(_e_doc(maps, h_mm), h_mm).items():
            result, top = s1._solve(mesh, kappa)
            rates[route] = float(result.reaction_heat_rate[top].sum())
        diff = abs(rates["meshloom"] - rates["extrude"]) / abs(rates["extrude"])
        rows.append((h_mm, rates["extrude"], rates["meshloom"], diff))
    for h_mm, a, b, diff in rows:
        print(f"E-L2 h={h_mm} mm: extrude {a:.9e} W, meshloom {b:.9e} W, relative difference {diff:.3e}")
    print("E-L2 shrinks:", all(r1[3] >= r2[3] for r1, r2 in zip(rows, rows[1:])))
    assert all(np.isfinite(r[1]) and np.isfinite(r[2]) for r in rows)


@pytest.mark.parametrize("cap, i", [("top", 1), ("bottom", 0)])
def test_a_footprint_polygon_edge_named_like_a_cap_keeps_its_name(cap, i):
    """A footprint side is named one level deeper than the layer's cap (<id>.<layer>.<feature>.<part> against
    <id>.<layer>.<cap>), so an edge named top or bottom clashes with nothing: the side stack.sub.pad.<cap> is on
    the faces facing y only, the cap stack.sub.<cap> on z faces only, and a selection on each takes its own
    (coordinator, 2026-11-29: the footprint-polygon refusal of 26626aa6 is dropped)."""
    edges = ["a", "b", "c"]
    edges[i] = cap
    pad = {"name": "pad", "type": "polygon", "points": [[1, 1], [3, 1], [1, 2]], "edges": edges, "material": "Cu"}
    side, layer_cap = f"stack.sub.pad.{cap}", f"stack.sub.{cap}"
    d = fdoc([BOX, STACK], _plan([pad], "FR4"), size="0.5 mm")
    d["geometry"]["components"]["c"]["selections"] = {"side": {"boundary": side}, "cap": {"boundary": layer_cap}}
    result = build_mesh3d(d, "c")
    by = {}
    for f in result.complex.faces:
        for n in f.provenance:
            by.setdefault(n, []).append(f)
    assert by[side] and all(f.axis not in (0, 2) for f in by[side])    # y-facing (or sloped): not a z face
    assert by[layer_cap] and all(f.axis == 2 for f in by[layer_cap])
    nodes = result.mesh.nodes
    for name, faces in (("side", by[side]), ("cap", by[layer_cap])):
        kind, tris = result.selections[name]
        assert kind == "boundary" and len(tris)
        z = nodes[tris][..., 2]
        if name == "cap":
            assert np.all(z == z.flat[0])
        else:
            assert not np.all(z == z.flat[0])


def test_footprint_edges_named_z0_and_z1_name_the_faces_the_user_named():
    pad = {"name": "pad", "type": "polygon", "points": [[1, 1], [3, 1], [1, 2]], "edges": ["z0", "z1", "x1"],
           "material": "Cu"}
    from simcase.geometry_engine3d import _build
    result = _build(fdoc([BOX, STACK], _plan([pad], "FR4"), size="0.5 mm"), "c", through_meshloom=True)
    by = {}
    for f in result.complex.faces:
        for n in f.provenance:
            by.setdefault(n, []).append(f)
    assert by["stack.sub.pad.z0"] and all(f.axis == 1 and f.coord == 10 ** 9 for f in by["stack.sub.pad.z0"])
    assert all(f.axis == 2 for f in by["stack.sub.bottom"] + by["stack.sub.top"])
