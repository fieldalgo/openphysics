"""Stage 5, slice 5-display: the display shape of general cylinders and spheres (``display_shapes3d``).

Pre-registered (2026-11-29, fixed before measuring):

- D2 names: on the G1c pull-request seeds, every mesh triangle under a provenance name belongs to exactly
  one display face (the complex face that holds it: display faces are the complex's, in its order) whose
  name set equals the set of provenance names holding that triangle; 0 unmapped, 0 ambiguous.
- D3 measures: each display face's area against its complex face's exact area, and each region's volume
  against ``CurvedComplex3D.volume_m3``, relative <= 1e-15; each drawn ring's polygon area against pi r^2
  is reported (the n-gon deficit 1 - sin(2 pi/n)/(2 pi/n)), not gated.
- D4 vertices: a planar face's vertices exactly on its integer plane; cylinder and sphere vertices on the
  exact surface within 1e-12 l (l = diagonal / 200); 0 violations.
- D5 sections: on 3 seeded planes per axis per G1c pull-request seed, every segment end on the exact
  intersection (straight ends exactly in the plane, circle ends within 1e-12 l of the circle), and the
  section's regions equal the brute-force oracle's non-void regions at 200 seeded points of the plane.
  Measured: the region part failed on 8 of 225 planes, the oracle's random points missing small real
  regions (recorded failed). D5' (after-result decision 2026-11-29-openphysics-geometry-stage5-slice5-
  display-d5-after-result) keeps 0 mismatches over the 200 points plus witnesses: each cylinder's or
  sphere's centre projected on the plane when the plane passes through its open interior, and one
  interior point of each box face rectangle the plane cuts. A tangent plane gives no witness; near-tangent
  and tangent planes are checked on their own (test_d5_near_tangent_and_tangent_planes).
- D6: display_shapes3d of C1, C4, C5 and C11 bit-identical to main (geometry3d_display_digests.json).
- D7: for every slice 5 refusal document (test_geometry_curved3d.py G6), display_shapes3d and build_mesh3d
  refuse with the same code, path and words: 100%.
D1 (Studio's agreement) is in the Studio tests.
"""

from __future__ import annotations

import functools
import hashlib
import json
import math
import random
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's kernel is not built", allow_module_level=True)

sys.path.insert(0, str(Path(__file__).parent))
import test_geometry_curved3d as C  # noqa: E402
from simcase import display_shapes3d, parse_geometry  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402
from simcase.geometry_engine3d import build_mesh3d  # noqa: E402
from platform_values import ON_LINUX, fingerprint, fingerprint_mismatches, read_fingerprints  # noqa: E402

PM = 10 ** 12
SEEDS = list(range(0, 200, 8))
DIGESTS = Path(__file__).parent / "geometry3d_display_digests.json"
#: macOS and Windows: libm can change the last bits of the drawn circles there, and so the digests. D6 and N2(i)
#: then compare these fingerprints instead (every integer and text field exactly, the floats to rounding: 1e-12
#: of the domain diagonal for coordinates, of the total face area for areas and of the domain volume for
#: volumes; tests/_support/platform_values.py). Linux keeps the digests.
FINGERPRINTS = Path(__file__).parent / "geometry3d_display_fingerprints.json"


@functools.lru_cache(maxsize=None)
def meshed(seed):
    """``(document, features, background, build_mesh3d of the document)`` of a G1c seed; D2 to D5 only read it."""
    d, feats, background = C.g1c_doc(seed)
    return d, feats, background, build_mesh3d(d)


def shapes_of(d):
    return display_shapes3d(parse_geometry(d))


def display_fingerprints(D, measures=True) -> dict:
    """Fingerprints of a drawing: "geometry" (the integer and text fields exactly; the faces' vertices and
    edges, concatenated in face order, and the length to rounding of the domain diagonal) and, with
    ``measures``, "areas" and "volumes"."""
    dom = D.domain
    diagonal = math.sqrt(sum(float(dom[a + "max"] - dom[a + "min"]) ** 2 for a in "xyz"))
    faces = []
    for f in D.faces:
        row = [list(f.names), list(np.shape(f.vertices)), list(np.shape(f.triangles)), list(np.shape(f.edges))]
        if measures:
            row += [f.index, f.shape, f.axis, f.coord, f.tag, f.exterior, list(f.minus), list(f.plus), f.segments]
        faces.append(row)
    exact = {"faces": faces,
             "triangles": np.concatenate([np.asarray(f.triangles).reshape(-1) for f in D.faces] or [np.zeros(0, int)])}
    floats = {"vertices": np.concatenate([np.asarray(f.vertices, float).reshape(-1) for f in D.faces] or [np.zeros(0)]),
              "edges": np.concatenate([np.asarray(f.edges, float).reshape(-1) for f in D.faces] or [np.zeros(0)])}
    if measures:
        exact["drawing"] = [D.shape, D.domain]
        floats["length"] = np.array([D.length])
    out = {"geometry": fingerprint(exact, floats, diagonal)}
    if measures:
        area = sum(float(f.area) for f in D.faces)
        volume = math.prod(float(dom[a + "max"] - dom[a + "min"]) for a in "xyz")
        out["areas"] = fingerprint({}, {"area": np.array([float(f.area) for f in D.faces])}, area)
        out["volumes"] = fingerprint({"regions": [[r.name, str(r.material), r.void, list(r.faces)] for r in D.regions]},
                                     {"volume": np.array([float(r.volume) for r in D.regions])}, volume)
    return out


def fingerprints_differ(D, stored, measures=True) -> dict:
    ours = display_fingerprints(D, measures)
    return {part: bad for part in stored if (bad := fingerprint_mismatches(ours[part], stored[part]))}


def digest(D) -> str:
    h = hashlib.sha256()
    h.update(json.dumps([D.shape, D.domain, repr(D.length)]).encode())
    for f in D.faces:
        h.update(json.dumps([f.index, f.shape, f.axis, f.coord, list(f.names), f.tag, f.exterior, list(f.minus),
                             list(f.plus), repr(f.area), f.segments]).encode())
        for a in (f.vertices, f.triangles, f.edges):
            h.update(np.ascontiguousarray(a).tobytes())
    for r in D.regions:
        h.update(json.dumps([r.name, str(r.material), r.void, repr(r.volume), list(r.faces)]).encode())
    return h.hexdigest()


# ----------------------------------------------------------------------------- D2, D3, D4

@pytest.mark.parametrize("seed", SEEDS)
def test_d2_d3_d4_faces_names_measures_and_vertices(seed, record_property):
    d, feats, _, result = meshed(seed)
    D = shapes_of(d)
    cx = result.complex
    assert D.shape == "general" and len(D.faces) == len(cx.faces)
    # D2
    held: dict = {}
    for name, tris in result.provenance_faces.items():
        for key in map(tuple, np.sort(np.asarray(tris).reshape(-1, 3), axis=1).tolist()):
            held.setdefault(key, set()).add(name)
    owner: dict = {}
    bad2 = 0
    for i, faces in enumerate(result.facet_faces):
        for key in map(tuple, np.sort(np.asarray(faces).reshape(-1, 3), axis=1).tolist()):
            if key in owner and owner[key] != i:
                bad2 += 1
            owner[key] = i
            bad2 += set(D.faces[i].names) != held.get(key, set())
    bad2 += sum(1 for key in held if key not in owner)
    # D3
    worst3 = 0.0
    for f, g in zip(D.faces, cx.faces):
        exact = (float(g.area[0]) + float(g.area[1]) * math.pi) / PM ** 2
        worst3 = max(worst3, abs(f.area - exact) / exact)
    for r in D.regions:
        if r.volume:
            worst3 = max(worst3, abs(r.volume - cx.volume_m3(r.name)) / cx.volume_m3(r.name))
    deficit = max((1 - math.sin(2 * math.pi / f.segments) / (2 * math.pi / f.segments)
                   for f in D.faces if f.shape == "cylinder"), default=0.0)
    # D4
    A = cx.analysis
    bad4 = 0
    tol = 1e-12 * D.length
    for f, g in zip(D.faces, cx.faces):
        v = f.vertices
        if f.shape == "plane":
            bad4 += int(np.sum(v[:, f.axis] != float(f.coord)))
        elif f.shape == "cylinder":
            c = next(e for e in A.cyls if e.i == g.feature)
            bad4 += int(np.sum(np.abs(np.hypot(v[:, 0] - c.cx, v[:, 1] - c.cy) - c.r) > tol))
        else:
            s = next(e for e in A.sphs if e.i == g.sphere)
            bad4 += int(np.sum(np.abs(np.linalg.norm(v - np.array(s.c, dtype=float), axis=1) - s.r) > tol))
    # circle vertices of planar faces: on their circle within tol
    for f, g in zip(D.faces, cx.faces):
        if f.shape != "plane":
            continue
        circles = [A.columns[lp[1]][0] for lp in g.loops if isinstance(lp, tuple)] + \
                  [A.columns[k][0] for k, _ in g.holes]
        ua, va = (i for i in range(3) if i != f.axis)
        for c in circles:
            rho = np.hypot(f.vertices[:, ua] - c.cx, f.vertices[:, va] - c.cy)
            near = np.abs(rho - c.r) < 1e-3 * c.r
            bad4 += int(np.sum(np.abs(rho[near] - c.r) > tol)) if near.any() else 1
    for key, value in {"d2_violations": bad2, "d3_worst": worst3, "ngon_deficit": deficit, "d4_violations": bad4}.items():
        record_property(key, value)
    assert bad2 == 0, f"D2 seed {seed}: {bad2}"
    assert worst3 <= 1e-15, f"D3 seed {seed}: {worst3:.3e}"
    assert bad4 == 0, f"D4 seed {seed}: {bad4}"


# ----------------------------------------------------------------------------- D5

def _witnesses(feats, axis, at):
    """D5' witness points (mm) on the plane axis = at: a cylinder's or sphere's centre projected on it when
    the plane passes through the open interior, and the centre of each box face rectangle the plane cuts
    (the box's cross-section, clipped to the domain)."""
    out = []
    for f in feats:
        if f["type"] == "cylinder":
            z0, z1 = C._clip_z(f)
            c = [Fraction(f["cx"]), Fraction(f["cy"]), (z0 + z1) / 2]
            r = Fraction(f["r"])
            inside = z0 < at < z1 if axis == 2 else abs(at - c[axis]) < r and z0 < z1
        elif f["type"] == "sphere":
            c = [Fraction(f[k]) for k in ("cx", "cy", "cz")]
            inside = abs(at - c[axis]) < Fraction(f["r"])
        else:
            lo = [max(Fraction(f[f"{a}min"]), 0) for a in "xyz"]
            hi = [min(Fraction(f[f"{a}max"]), C.GRID[i]) for i, a in enumerate("xyz")]
            c = [(a + b) / 2 for a, b in zip(lo, hi)]
            inside = all(lo[i] < hi[i] for i in range(3)) and lo[axis] < at < hi[axis]
        if inside:
            p = list(c)
            p[axis] = Fraction(at)
            out.append(p)
    return out


def _oracle_regions(feats, background, axis, at_mm, rng, n=200, witnesses=True):
    points = []
    for _ in range(n):
        p = [Fraction(rng.random()) * C.GRID[i] for i in range(3)]
        p[axis] = Fraction(at_mm)
        points.append(p)
    if witnesses:
        points += _witnesses(feats, axis, Fraction(at_mm))
    out = set()
    for p in points:
        region, material = C.oracle(feats, background, [C._R(v) for v in p])
        if material is not None:
            out.add(region)
    return out


@pytest.mark.parametrize("seed", SEEDS)
def test_d5_sections_are_exact_and_meet_the_oracle_s_regions(seed, record_property):
    d, feats, background, result = meshed(seed)
    D = shapes_of(d)
    cx = result.complex                       # the curved features' exact data
    A = cx.analysis
    rng = random.Random(5_000_000 + seed)
    bad, mismatched = 0, []
    tol = 1e-12 * D.length
    for axis in range(3):
        for _ in range(3):
            at_mm = Fraction(rng.randint(1, 10 ** 6 - 1), 10 ** 6) * C.GRID[axis]
            at = int(at_mm * 10 ** 9)                  # pm
            cut = D.section(axis, at)
            for seg, fi in zip(cut["segments"], cut["faces"].tolist()):
                f = D.faces[fi]
                for p in seg:
                    bad += p[axis] != float(at)
                    if f.shape == "plane":
                        bad += p[f.axis] != float(f.coord)
                    elif f.shape == "cylinder":
                        c = next(e for e in A.cyls if e.i == cx.faces[fi].feature)
                        if axis != 2:
                            bad += abs(math.hypot(p[0] - c.cx, p[1] - c.cy) - c.r) > tol
                    else:
                        s = next(e for e in A.sphs if e.i == cx.faces[fi].sphere)
                        rho = math.dist([p[i] for i in range(3) if i != axis], [s.c[i] for i in range(3) if i != axis])
                        bad += abs(rho - math.sqrt(s.r ** 2 - (at - s.c[axis]) ** 2)) > tol
            oracle = _oracle_regions(feats, background, axis, at_mm, rng)
            if set(cut["regions"]) != oracle:
                mismatched.append((axis, str(at_mm), sorted(cut["regions"]), sorted(oracle)))
    record_property("d5_violations", bad)
    record_property("d5_region_mismatches", json.dumps(mismatched))
    assert bad == 0, f"D5 seed {seed}: {bad} segment ends off the exact intersection"
    assert not mismatched, f"D5 seed {seed}: regions differ from the oracle: {mismatched}"


# ----------------------------------------------------------------------------- D6, D7

@pytest.mark.parametrize("name", ["C1", "C4", "C5", "C11"])
def test_d6_builder_shapes_are_drawn_as_on_main(name):
    import test_geometry_display3d as G
    expected = json.loads(DIGESTS.read_text(encoding="utf-8"))["digests"][name]
    D = shapes_of(getattr(G, name.lower())())
    if ON_LINUX:
        assert digest(D) == expected
    assert fingerprints_differ(D, read_fingerprints(FINGERPRINTS)["d6"][name]) == {}


@pytest.mark.parametrize("case", sorted(C.G6))
def test_d7_display_refuses_what_the_engine_refuses_in_its_words(case):
    feats, index, message = C.G6[case]
    d = C.s1.doc(feats, unit="m", domain=(-1, 1, -1, 1, 0, 1), background="FR4", size="0.2 m")
    with pytest.raises(GeometryError) as built:
        build_mesh3d(d)
    with pytest.raises(GeometryError) as shown:
        shapes_of(d)
    b, s = built.value, shown.value
    assert (str(s), s.code, s.path) == (str(b), b.code, b.path) == (message, "E-3D-COMBINATION",
                                                                    f"geometry.components.c.features[{index}]")


def test_d5_near_tangent_and_tangent_planes(record_property):
    """D5' edge cases: planes just inside a sphere's and a cylinder's surface (the region is met and has a
    witness), and exactly tangent planes (no witness: the section must not list the region there)."""
    feats = [{"name": "blk", "type": "box", "xmin": 0, "xmax": 2, "ymin": 0, "ymax": 3, "zmin": 0, "zmax": 2,
              "material": "m1"},
             {"name": "s", "type": "sphere", "cx": 3, "cy": 1.5, "cz": 1, "r": 0.5, "material": "ms"},
             {"name": "c", "type": "cylinder", "cx": 1, "cy": 1.5, "r": 0.5, "zmin": 0.5, "zmax": 1.5, "material": "mc"}]
    d = C.s1.doc(feats, domain=(0, 4, 0, 3, 0, 2), background="bg", size="0.25 mm")
    D = shapes_of(d)
    eps = Fraction(1, 10 ** 6)                         # mm
    cases = [("sphere near-tangent", 2, Fraction(3, 2) - eps, "s", True),
             ("sphere tangent", 2, Fraction(3, 2), "s", False),
             ("sphere near-tangent in x", 0, Fraction(7, 2) - eps, "s", True),
             ("sphere tangent in x", 0, Fraction(7, 2), "s", False),
             ("cylinder near-tangent in x", 0, Fraction(3, 2) - eps, "c", True),
             ("cylinder tangent in x", 0, Fraction(3, 2), "c", False)]
    bad = []
    rng = random.Random(77)
    for name, axis, at, region, met in cases:
        cut = D.section(axis, int(at * 10 ** 9))
        oracle = _oracle_regions(feats, "bg", axis, at, rng)
        if (region in cut["regions"]) != met or set(cut["regions"]) != oracle:
            bad.append((name, sorted(cut["regions"]), sorted(oracle)))
    record_property("d5_tangent_mismatches", json.dumps(bad))
    assert not bad, bad


def test_d5_a_builder_shape_at_a_tangent_plane():
    """The open-extent rule on a builder shape (C4: via r = 0.3 m at the origin through [-1, 1]^2 x [0, 1]):
    a plane 1 um inside the via's side lists it, the tangent plane x = 0.3 m does not (before slice
    5-display it did)."""
    import test_geometry_display3d as G
    D = shapes_of(G.c4())
    inside = next(f for f in D.faces if f.shape == "cylinder").plus[0]     # the via's region
    assert inside in D.section("x", 3 * 10 ** 11 - 10 ** 6)["regions"]
    assert inside not in D.section("x", 3 * 10 ** 11)["regions"]
