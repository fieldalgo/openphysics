# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The stage 8c/8d corpus (cad_cleanup_cases.json) recomputed apart from any implementation of contract
version 16: the STEP files are the generator's bytes, their free edges, loops and gaps follow from the files'
own vertices, and every volume, area and heat flow follows from its construction by a route of its own.
Registered cases are not run here."""
import importlib.util
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parent
CORPUS = json.loads((HERE / "cad_cleanup_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
ROOT = HERE.parent.parent


def generator():
    spec = importlib.util.spec_from_file_location("cad_cleanup_steps", HERE / "cad_cleanup_steps.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_ids_families_statuses_and_gaps():
    ids = [c["id"] for c in CORPUS["cases"]]
    assert len(ids) == len(set(ids)) == 44
    assert {c["family"] for c in CORPUS["cases"]} == {"IO", "CR", "CD", "RE", "RC", "RA"}
    for c in CORPUS["cases"]:
        assert c["id"].startswith(c["family"]) and c["status"] == "registered"
        assert set(c["platforms"]) <= set(CORPUS["platforms"])
        assert set(c["contract_gaps"]) <= set(CORPUS["contract_gaps"]), c["id"]
        assert c["contract"].startswith("v16"), c["id"]


def test_files_are_the_generators_bytes():
    made = generator().files()
    for name, (_, text, _) in made.items():
        assert (HERE / "data" / "cad_step" / "stage8" / name).read_bytes() == text.encode("utf-8"), name
    for c in CORPUS["cases"]:
        for f in c["setup"].get("files", []):
            assert (ROOT / f).is_file(), c["id"]
        if "file" in c["setup"]:
            assert (ROOT / c["setup"]["file"]).is_file(), c["id"]
            name = Path(c["setup"]["file"]).name
            if "face_entities" in c["setup"]:
                assert made[name][2] == c["setup"]["face_entities"], c["id"]


# ------------------------------------------------------------------ a reader of the files' own topology

def parse(path):
    """Faces of a Part 21 file as loops of vertex coordinates and edge ids, read by regular expressions."""
    ent = dict(re.findall(r"^#(\d+)=(.*);$", path.read_text(encoding="utf-8"), re.MULTILINE))

    def refs(s):
        return [int(x) for x in re.findall(r"#(\d+)", s)]

    def point(i):
        m = re.match(r"CARTESIAN_POINT\('',\(([^)]*)\)\)", ent[str(i)])
        return np.array([float(x) for x in m.group(1).split(",")])

    faces = {}
    for v in ent.values():
        m = re.match(r"ADVANCED_FACE\('([^']*)',\((#\d+)\)", v)
        if not m:
            continue
        loop = refs(ent[str(refs(ent[m.group(2)[1:]])[0])])          # FACE_OUTER_BOUND -> EDGE_LOOP's edges
        edges = []
        for oe in loop:
            curve = refs(ent[str(oe)])[0]
            a, b = refs(ent[str(curve)])[:2]
            pa, pb = point(refs(ent[str(a)])[0]), point(refs(ent[str(b)])[0])
            edges.append((curve, pa, pb))
        faces[m.group(1)] = edges
    shell = "CLOSED_SHELL" if any(v.startswith("CLOSED_SHELL") for v in ent.values()) else "OPEN_SHELL"
    solid = any(v.startswith("MANIFOLD_SOLID_BREP") for v in ent.values())
    return faces, shell, solid


def free_edges(faces):
    use = {}
    seg = {}
    for edges in faces.values():
        for curve, a, b in edges:
            use[curve] = use.get(curve, 0) + 1
            seg[curve] = (a, b)
    return {c: seg[c] for c, n in use.items() if n == 1}


def point_to_segment(p, a, b):
    d = b - a
    t = np.clip(np.dot(p - a, d) / np.dot(d, d), 0.0, 1.0)
    return float(np.linalg.norm(p - (a + t * d)))


def along(e, f, n=2001):
    """The largest distance from a point of edge e to edge f (G1's registered reading)."""
    return max(point_to_segment(e[0] + s * (e[1] - e[0]), *f) for s in np.linspace(0, 1, n))


def loops(free):
    """Free edges joined through shared vertices: (edge count, length, planar within 1e-6 of its size)."""
    keys = list(free)
    parent = {k: k for k in keys}

    def find(k):
        while parent[k] != k:
            k = parent[k]
        return k
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            if any(np.allclose(p, q, atol=0, rtol=0) for p in free[a] for q in free[b]):
                parent[find(a)] = find(b)
    out = []
    for root in {find(k) for k in keys}:
        members = [k for k in keys if find(k) == root]
        pts = np.array([p for k in members for p in free[k]])
        size = float(np.ptp(pts, axis=0).max())
        centred = pts - pts.mean(axis=0)
        normal = np.linalg.svd(centred)[2][-1]
        planar = float(np.abs(centred @ normal).max()) <= 1e-6 * size
        out.append((len(members), sum(float(np.linalg.norm(free[k][1] - free[k][0])) for k in members), planar))
    return out


def measures(path):
    faces, shell, solid = parse(path)
    free = free_edges(faces)
    gap = {}
    nearest = {}
    for e in free:
        dist = {f: max(along(free[e], free[f]), along(free[f], free[e])) for f in free if f != e}
        nearest[e] = min(dist, key=dist.get)
        gap[e] = dist[nearest[e]]
    mutual = all(nearest[nearest[e]] == e for e in free)
    alongside = all(gap[e] <= 0.5 * min(float(np.linalg.norm(free[e][1] - free[e][0])),
                                        float(np.linalg.norm(free[nearest[e]][1] - free[nearest[e]][0])))
                    for e in free)
    if not free:
        return {"solid": solid, "shell": shell, "free_edges": 0, "largest_gap_mm": None, "loops": [],
                "repairable_at_mm": None}
    return {"solid": solid, "shell": shell, "free_edges": len(free), "largest_gap_mm": max(gap.values()),
            "loops": loops(free), "repairable_at_mm": max(gap.values()) if mutual and alongside else None}


@pytest.mark.parametrize("cid", ["IO2", "IO3", "IO4", "IO6"])
def test_open_solid_measures_follow_from_the_files(cid):
    c = CASES[cid]
    m = measures(ROOT / c["setup"]["file"])
    e = c["expect"]
    assert m["solid"] and m["shell"] == "CLOSED_SHELL" and e["open_kind"] == "open_solid"
    assert m["free_edges"] == e["free_edges"]
    if isinstance(e.get("largest_gap_mm"), dict):
        assert m["largest_gap_mm"] == pytest.approx(e["largest_gap_mm"]["value"], abs=1e-9)
    if e["repairable_at_mm"] is None:
        assert m["repairable_at_mm"] is None
    else:
        want = e["repairable_at_mm"]
        assert want["max"] - want["min"] == pytest.approx(1e-6, abs=1e-15) and want["float_slack"] == 1e-12
        # the files' exact gaps are the lower end: an estimate below the gap would not repair
        assert m["repairable_at_mm"] == pytest.approx(want["min"], abs=1e-9)
    if "loops" in e:
        got = sorted(m["loops"], key=lambda x: x[1])
        assert len(got) == e["loops"]["count"]
        assert all(n == e["loops"]["each"]["edges"] and planar is e["loops"]["each"]["planar"] for n, _, planar in got)
        want = ([x["value"] for x in e["loops"]["lengths_mm"]] if "lengths_mm" in e["loops"]
                else [e["loops"]["each"]["length_mm"]["value"]] * e["loops"]["count"])
        assert [length for _, length, _ in got] == pytest.approx(sorted(want), abs=1e-9)


def test_closed_cube_and_surface_model():
    m = measures(ROOT / CASES["IO1"]["setup"]["file"])
    assert m["solid"] and m["free_edges"] == 0
    faces, shell, solid = parse(ROOT / CASES["IO5"]["setup"]["file"])
    assert not solid and shell == "OPEN_SHELL" and len(faces) == 5
    assert CASES["IO5"]["expect"]["open_kind"] == "surface_model"


def test_g1_the_smallest_distance_ties_at_the_corners():
    """Why G1 is a gap: by the smallest distance, a lifted side edge is as near the perpendicular top edge
    (0.01 mm, at the shared corner's column) as its partner."""
    faces, _, _ = parse(ROOT / CASES["IO2"]["setup"]["file"])
    free = free_edges(faces)
    side = [f for f in free if np.allclose([free[f][0][2], free[f][1][2]], 10)]
    top = [f for f in free if f not in side]
    e = side[0]

    def smallest(a, b):
        return min(min(point_to_segment(p, *b) for p in a), min(point_to_segment(p, *a) for p in b))
    assert sorted(round(smallest(free[e], free[t]), 12) for t in top)[:3] == [0.01, 0.01, 0.01]


def test_sewn_bounds_hold_the_cube_and_the_gap():
    for cid, g in (("IO2", 0.01), ("IO6", 0.5), ("CR1", 0.01)):
        e = CASES[cid]["expect"]
        e = e.get("import_with_repair_at_listed_value", e)
        assert e["volume_mm3"]["min"] == 1000.0 and e["volume_mm3"]["max"] == pytest.approx(1000 + 100 * g)
        assert e["area_mm2"]["max"] == pytest.approx(600 + 40 * g)
    assert CASES["IO3"]["expect"]["import_with_repair_at_listed_value"]["volume_mm3"]["max"] == 1005.0


def test_patched_cube_and_its_heat():
    e = CASES["CR4"]["expect"]
    assert e["volume_mm3"]["value"] == 10 ** 3 and e["area_mm2"]["value"] == 6 * 10 ** 2
    k, area, dt, length = 10.0, (10e-3) ** 2, 100.0, 10e-3
    assert CASES["CR8"]["expect"]["heat_flow_W"]["value"] == pytest.approx(k * area * dt / length, rel=1e-15)


# ------------------------------------------------------------------ closed forms by a route of their own

def corner_area(r):
    """The area a fillet of radius r removes from a right-angled corner, by quadrature of the gap between
    the corner's sides and the quarter circle."""
    from scipy.integrate import quad
    return quad(lambda x: r - math.sqrt(r * r - (r - x) ** 2), 0, r, epsabs=1e-14)[0]


def plate_volume(removed=()):
    """The CD plate's volume with some features removed, from areas in the xy plane times heights."""
    holes = {2.0: 5.0, 4.0: 5.0, 8.0: 5.0}
    fillets = (1.0, 3.0, 0.5)
    area = 60 * 40 - 0.5 * 1 * 1
    v = area * 5
    for r in fillets:
        if ("fillet", r) not in removed:
            v -= corner_area(r) * 5
    if ("chamfer", 1) in removed:
        v += 0.5 * 5
    for d, h in holes.items():
        if ("hole", d) not in removed:
            v -= math.pi * (d / 2) ** 2 * h
    if ("hole", 3.0) not in removed:
        v -= math.pi * 1.5 ** 2 * 2
    return v


def test_defeature_volumes():
    v = CASES["CD1"]["setup"]["body"]["volume_mm3"]
    assert v == pytest.approx(plate_volume(), rel=1e-11)
    assert CASES["CD1"]["expect"]["volume_mm3"]["value"] == pytest.approx(
        plate_volume({("hole", 2.0), ("hole", 4.0), ("hole", 3.0)}), rel=1e-11)
    assert CASES["CD2"]["expect"]["volume_mm3"]["value"] == pytest.approx(
        plate_volume({("fillet", 1.0), ("fillet", 0.5)}), rel=1e-11)
    assert CASES["CD3"]["expect"]["chamfers_mm 1.5"]["volume_mm3"]["value"] == pytest.approx(
        plate_volume({("chamfer", 1)}), rel=1e-11)
    assert CASES["CD3"]["expect"]["chamfers_mm 1.4"]["volume_mm3"]["value"] == pytest.approx(plate_volume(), rel=1e-11)
    everything = {("hole", 2.0), ("hole", 4.0), ("hole", 8.0), ("hole", 3.0), ("fillet", 1.0), ("fillet", 3.0),
                  ("fillet", 0.5), ("chamfer", 1)}
    assert CASES["CD4"]["expect"]["volume_mm3"]["value"] == pytest.approx(plate_volume(everything), rel=1e-12)
    assert CASES["CD5"]["expect"]["volume_mm3"]["value"] == pytest.approx(
        plate_volume(everything - {("hole", 4.0)}), rel=1e-11)
    assert CASES["CD7"]["expect"]["volume_mm3"]["value"] == pytest.approx(plate_volume(), rel=1e-11)
    chamfer = CASES["CD3"]["expect"]["chamfers_mm 1.5"]["groups"][0]["size_mm"]["value"]
    assert chamfer == pytest.approx(math.dist((59, 0), (60, 1)), abs=1e-11) and 1.4 < chamfer < 1.5
    diagonal = CASES["CD1"]["setup"]["body"]["diagonal_mm"]
    assert diagonal == pytest.approx(math.dist((0, 0, 0), (60, 40, 5)), rel=1e-11) and 72 < diagonal < 80


def test_boss_case_and_box_heat():
    boss = math.pi * 1.5 ** 2 * 2
    assert CASES["CD6"]["setup"]["body"]["volume_mm3"] == pytest.approx(20 * 20 * 5 - math.pi * 5 + boss, rel=1e-11)
    assert CASES["CD6"]["expect"]["volume_mm3"]["value"] == pytest.approx(2000 + boss, rel=1e-11)
    # the box held at 400 K and 300 K on its x faces: one-dimensional, by a two-node finite difference
    k, area, length = 10.0, 40e-3 * 5e-3, 60e-3
    stiffness = k * area / length * np.array([[1, -1], [-1, 1]])
    flow = (stiffness @ np.array([400.0, 300.0]))[0]
    assert CASES["CD9"]["expect"]["defeatured_heat_flow_W"]["value"] == pytest.approx(flow, rel=1e-11)


def enclosed(shape, lo, hi, margin, axis="z"):
    lo, hi = np.array(lo, float), np.array(hi, float)
    if shape == "box":
        m = np.array(margin, float) if np.ndim(margin) else np.full((3, 2), margin, float)
        return float(np.prod((hi + m[:, 1]) - (lo - m[:, 0])))
    corners = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])])
    centre = (lo + hi) / 2
    if shape == "sphere":
        return 4 / 3 * math.pi * (np.linalg.norm(corners - centre, axis=1).max() + margin) ** 3
    a = "xyz".index(axis)
    radial = np.delete(corners - centre, a, axis=1)
    radius = np.linalg.norm(radial, axis=1).max() + margin["radial"]
    return math.pi * radius ** 2 * (hi[a] - lo[a] + sum(margin["axial"]))


def test_enclosure_volumes():
    lo, hi, plate = (0, 0, 0), (20, 10, 5), 1000.0
    assert CASES["RE1"]["expect"]["volume_mm3"]["value"] == pytest.approx(enclosed("box", lo, hi, 5) - plate)
    assert CASES["RE2"]["expect"]["volume_mm3"]["value"] == pytest.approx(
        enclosed("box", lo, hi, [[1, 2], [3, 4], [0, 5]]) - plate)
    assert CASES["RE3"]["expect"]["volume_mm3"]["value"] == pytest.approx(
        enclosed("cylinder", lo, hi, {"radial": 2, "axial": [1, 1]}) - plate, rel=1e-11)
    re4 = CASES["RE4"]["expect"]
    assert re4["geometry"]["cylinder_minus_plate_mm3"] == pytest.approx(
        enclosed("cylinder", lo, hi, {"radial": 0, "axial": [0, 0]}, "x") - plate, rel=1e-11)
    # the four long edges of the plate lie on the cylinder (radius = the corners' distance from the axis), so the
    # region between them is four circular segments touching only along those edges
    corners = [math.hypot(y - 5, z - 2.5) for y in (0, 10) for z in (0, 5)]
    assert all(c == pytest.approx(re4["geometry"]["radius_mm"], rel=1e-12) for c in corners)
    assert re4["params"]["count"] == len(corners) == 4
    assert CASES["RE5"]["expect"]["volume_mm3"]["value"] == pytest.approx(
        enclosed("sphere", lo, hi, 1) - plate, rel=1e-11)
    assert CASES["RE6"]["expect"]["volume_mm3"]["value"] == enclosed("box", lo, hi, 5)
    assert CASES["RE7"]["expect"]["volume_mm3"]["value"] == pytest.approx(
        enclosed("box", (0, 0, 0), (35, 10, 5), 2) - plate - 125)


def test_series_heat_through_the_region():
    """Two layers 5 mm thick (k 10 and 1 W/(m K)) on 200 mm2, by a three-node linear solve."""
    k1, k2, t, area = 10.0, 1.0, 5e-3, 200e-6
    a, b = k1 * area / t, k2 * area / t
    # unknown: the interface temperature; ends held at 400 and 300 K
    ti = (a * 400 + b * 300) / (a + b)
    e = CASES["RE9"]["expect"]
    assert e["interface_temperature_K"]["value"] == pytest.approx(ti, rel=1e-11)
    assert e["heat_flow_W"]["value"] == pytest.approx(a * (400 - ti), rel=1e-11)


def test_cavity_volumes():
    assert CASES["RC1"]["expect"]["volume_mm3"]["value"] == pytest.approx(4 / 3 * math.pi * 216, rel=1e-11)
    assert CASES["RC1"]["expect"]["from_volume_mm3"]["value"] == pytest.approx(4 / 3 * math.pi * 784, rel=1e-11)
    assert CASES["RC2"]["expect"]["sum_mm3"]["value"] == 4 ** 3 + 6 * 4 * 4


def test_assembly_regions():
    """RA: the boxes of placed instances, the region volumes and contact areas, by a route of their own."""
    plate = 20 * 10 * 5
    assert CASES["RA1"]["expect"]["volume_mm3"]["value"] == enclosed("box", (0, 0, 0), (50, 10, 5), 5) - 2 * plate
    assert CASES["RA1"]["expect"]["contact_area_total_mm2"]["value"] == 2 * 2 * (200 + 100 + 50)
    assert CASES["RA1b"]["expect"]["volume_mm3"]["value"] == enclosed("box", (0, 0, 0), (40, 10, 5), 5) - 2 * plate
    shared = 10 * 5
    areas = [c["area_mm2"]["value"] for c in CASES["RA1b"]["expect"]["contacts"]]
    assert areas == [shared, 700 - shared, 700 - shared]
    # RA2: the turned rod's exact box from its two rim circles sampled densely, turned by scipy's rotation
    from scipy.spatial.transform import Rotation
    turn = Rotation.from_rotvec(np.radians(90) * np.array([1, 1, 1]) / math.sqrt(3))
    t = np.linspace(0, 2 * math.pi, 400001)
    rims = np.concatenate([np.stack([5 * np.cos(t), 5 * np.sin(t), np.full_like(t, z)], axis=1) for z in (0, 20)])
    placed = turn.apply(rims)
    e = CASES["RA2"]["expect"]
    lo, hi = placed.min(axis=0) - 2, placed.max(axis=0) + 2
    assert np.allclose(e["bbox_mm"]["value"], [lo, hi], atol=1e-8)      # sampling at 400001 points: 1e-9 of r
    assert np.prod(hi - lo) - math.pi * 25 * 20 == pytest.approx(e["volume_mm3"]["value"], rel=1e-8)
    assert e["contacts"][0]["area_mm2"]["value"] == pytest.approx(2 * math.pi * 5 * 20 + 2 * math.pi * 25, rel=1e-12)
    corners = turn.apply(np.array([[x, y, z] for x in (-5, 5) for y in (-5, 5) for z in (0, 20)]))
    not_half = (corners.max(axis=0) - corners.min(axis=0)) / 2
    assert np.allclose(e["not_bbox_half_extents_mm"], not_half, atol=1e-9)
    assert (not_half - (hi - lo - 4) / 2).min() > 0.5           # the turned box's box is visibly larger
    # RA2b: the plate's placed corners
    corners = Rotation.from_rotvec(np.radians(45) * np.array([0, 0, 1])).apply(
        np.array([[x, y, z] for x in (0, 20) for y in (0, 10) for z in (0, 5)]))
    lo, hi = corners.min(axis=0) - 2, corners.max(axis=0) + 2
    e = CASES["RA2b"]["expect"]
    assert np.allclose(e["bbox_mm"]["value"], [lo, hi], atol=1e-9)
    assert e["volume_mm3"]["value"] == pytest.approx(np.prod(hi - lo) - plate, rel=1e-11)


def test_thin_and_surface_repairs():
    """CR9: one square declared as a solid has four free edges in one planar loop and no estimate; whatever
    patches it encloses nothing. CR10: the face sets are surface models."""
    m = measures(ROOT / CASES["CR9"]["setup"]["file"])
    assert m["solid"] and m["free_edges"] == 4 and m["repairable_at_mm"] is None
    assert [(n, round(length, 9), planar) for n, length, planar in m["loops"]] == [(4, 40.0, True)]
    limit = 1e-9 * (10 * math.sqrt(2)) ** 3
    assert f"{float(f'{limit:.12g}')}" in CASES["CR9"]["expect"]["params"]["volume_mm3"]
    for f in CASES["CR10"]["setup"]["files"]:
        _, shell, solid = parse(ROOT / f)
        assert not solid and shell == "OPEN_SHELL"


def test_countersunk_plate():
    """CD11: the countersink beyond the 4 mm bore by quadrature of the cone's radius, r(z) = 2 + (z - 4) on
    z 4 to 5, against the bore r = 2."""
    from scipy.integrate import quad
    countersink = quad(lambda z: math.pi * ((2 + (z - 4)) ** 2 - 2 ** 2), 4, 5, epsabs=1e-14)[0]
    c = CASES["CD11"]
    assert c["setup"]["body"]["countersink_volume_mm3"] == pytest.approx(countersink, rel=1e-11)
    full = 20 * 20 * 5 - math.pi * 1 * 5 - math.pi * 4 * 5 - countersink
    assert c["setup"]["body"]["volume_mm3"] == pytest.approx(full, rel=1e-11)
    kept = c["expect"]["holes_mm 5, keep the failed faces"]
    assert kept["volume_mm3"]["value"] == pytest.approx(full + math.pi * 1 * 5, rel=1e-11)
    assert c["expect"]["holes_mm 5"]["params"]["complete"] is True


def test_lids_lifted_0p2_and_0p3_close_by_extension_to_a_box():
    """CR11: each file's free edges and gap from its own vertices, and the extended box's volume and area."""
    c = CASES["CR11"]
    for f, g in zip(c["setup"]["files"], (0.2, 0.3)):
        m = measures(ROOT / f)
        assert m["free_edges"] == 8 and m["largest_gap_mm"] == pytest.approx(g, abs=1e-9)
        assert m["repairable_at_mm"] == pytest.approx(g, abs=1e-9)
        want = c["expect"]["values"][str(g)]
        assert want["volume_mm3"] == pytest.approx(10 * 10 * (10 + g), rel=1e-15)
        assert want["area_mm2"] == pytest.approx(2 * 10 * 10 + 4 * 10 * (10 + g), rel=1e-15)
