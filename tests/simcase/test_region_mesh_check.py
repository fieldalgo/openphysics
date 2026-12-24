# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``results.mesh_check``: the largest stress and heat flux, and the region documents (docs/packages/simcase/mesh_check.md).

Registered on 2026-12-23 before the code, with one amendment before the code of this part; limits, cases and gates are not moved.
G4: fields without an upper limit at a corner. G5: finite peaks at elliptic holes, and listed points with a bounded peak. G6 and
G16: whole documents with the answer written by hand. G7: the exponents. G9 units, G10 the check changes no result, G11 the
change against a solve on a mesh split here, G12 the split mesh, G13 refusals."""

import copy
from functools import partial
import json
import math
from pathlib import Path

import numpy as np
import pytest

import mesh_check_documents as documents
import rectangle_mesh_check_cases as cases
from galerkin import Mesh
from galerkin.elasticity import solve_elasticity
from galerkin.thermal import solve_steady_heat
from simcase import Document, DocumentError, rectangle_mesh_check, run
from simcase.corner_exponents import elastic_exponent, heat_exponent
from simcase.listed_points import ListedPoint, listed_points, region_complex
from simcase.mechanics_mesh_check import CHANGE_LIMIT
from simcase.mesh_check_peaks import FLUX, STRESS, judge, von_mises
from simcase.mesh_split import document_circles, split_mesh
from simcase.thermal_regions import build_region_mesh_03

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
CLAMPED = documents.CLAMPED


def read(d):
    doc = Document.from_dict(copy.deepcopy(d))
    doc.validate()
    return doc


def solved(d):
    return run(Document.from_dict(copy.deepcopy(d)), verbose=False)


def check(d):
    return solved(d).summary()["mesh_check"]


def peak(entry):
    return entry.get("von_mises_stress_peak") or entry["heat_flux_peak"]


def fields(result):
    return result.fields if hasattr(result, "fields") else result._raw_arrays()


def warned(result, code):
    return [d for d in result.summary()["diagnostics"] if d["code"] == code]


# ----------------------------------------------------------------------------- G7

def test_g7_the_exponents_against_closed_equations_and_a_second_method():
    one = (1.0, 0.3)
    get = lambda angle, a, b, m=one, plane="strain": elastic_exponent([(math.radians(angle), m)], (a, b), plane).value     # noqa: E731
    free, clamped, normal, tangential = "free", "clamped", "normal held", "tangential held"
    for angle in (225, 270, 315):
        for faces in ((free, free), (clamped, clamped)):
            assert get(angle, *faces) == pytest.approx(cases.corner_exponent(angle, faces, 1.8)[0], abs=1e-4)
    for plane, kappa in (("strain", 1.8), ("stress", 2.7 / 1.3)):
        assert get(90, clamped, free, plane=plane) == pytest.approx(cases.corner_exponent(90, (clamped, free), kappa)[0], abs=1e-4)
    for angle, a, b, value in ((360, free, free, 0.5), (120, normal, normal, 0.5), (135, normal, normal, 1 / 3),
                               (270, normal, normal, 1 / 3), (180, normal, clamped, 0.5),
                               (270, normal, clamped, 1 / 3), (180, tangential, free, 0.5), (270, tangential, free, 1 / 3),
                               (180, tangential, normal, 0.5), (180, clamped, free, 0.5)):
        assert get(angle, a, b) == pytest.approx(value, abs=1e-4), (angle, a, b)
        assert get(angle, b, a) == pytest.approx(get(angle, a, b), abs=1e-9)
    for angle, a, b, nu, rounded in ((135, normal, clamped, 0.3, 0.759), (90, clamped, free, 0.1, 0.867),
                                     (90, clamped, free, 0.499, 0.595)):             # published to three digits
        value = cases.corner_exponent(angle, (a, b), 3 - 4 * nu)[0]
        assert round(value, 3) == rounded and get(angle, a, b, (1.0, nu)) == pytest.approx(value, abs=1e-4)
    for angle, a, b, value in ((270, free, free, 2 / 3), (270, "fixed", "fixed", 2 / 3), (180, "fixed", free, 0.5),
                               (270, "fixed", free, 1 / 3)):
        assert heat_exponent([(math.radians(angle), 1.0)], (a, b)).value == pytest.approx(value, abs=1e-9)
    quarter = math.pi / 2
    for ratio in (0.1, 10.0):
        assert heat_exponent([(quarter, ratio), (3 * quarter, 1.0)], None).value == \
            pytest.approx(cases.inclusion_exponent(ratio)[0], abs=1e-4)
    chess = heat_exponent([(quarter, k) for k in (1000.0, 1.0, 1000.0, 1.0)], None).value
    assert chess == pytest.approx(4 / math.pi * math.atan(1 / math.sqrt(1000)), abs=1e-4)
    # The corner of an inclusion has no closed equation here: finite elements over the angle, first where the answer is known.
    assert cases.exponent_by_elements([(270, *one)], closed=False) == pytest.approx(0.544484, abs=1e-4)
    for plane in ("strain", "stress"):
        for ratio in (0.1, 10.0):
            found = elastic_exponent([(quarter, (ratio, 0.3)), (3 * quarter, one)], None, plane)
            assert found.value == pytest.approx(cases.exponent_by_elements([(90, ratio, 0.3), (270, *one)], plane), abs=1e-4)


def test_two_exponents_that_nearly_agree_are_nothing_certain():
    """A clamped face beside a free one has a real exponent at 140 degrees and a complex pair at 150; where they meet, near 142,
    the search does not choose, and the document's point is of unknown strength."""
    get = lambda angle: elastic_exponent([(math.radians(angle), (1.0, 0.3))], ("clamped", "free"), "strain")      # noqa: E731
    assert get(140).certain and get(140).imaginary == 0 and get(150).certain and get(150).imaginary > 0.05
    assert not get(142).certain and get(142).value is None


# ----------------------------------------------------------------------------- G4, G5

def _values(field):
    return np.linalg.norm(field.flux, axis=1) if field.flux is not None else von_mises(field.stress, field.stress_zz)


def test_g4_a_peak_without_limit_is_called_so_and_never_sent_to_a_finer_mesh():
    rules, slopes, text = [], [], partial("{:.3f}".format)
    corners = {**{k: v for k, v in cases.CASES.items() if k.startswith("corner")}, **cases.CORNERS}
    for name, (solve, sizes) in corners.items():
        found = {n: solve(n) for n in (*sizes, sizes[-1] + 1)}
        for n in sizes:
            a, b = found[n], found[n + 1]
            strength = "strong" if 1 - a.exponent >= 0.10 else "weak"
            q = judge(FLUX if a.flux is not None else STRESS, [ListedPoint((0.0, 0.0), "the corner", strength, a.exponent)],
                      *((f.mesh.nodes, f.mesh.triangles, _values(f)) for f in (a, b)))
            words = q.statement(0, CHANGE_LIMIT, text, lambda p: "(0, 0)")
            assert "helps" not in words and ("Do not refine" in words or "does not settle it" in words), (name, n)
            rules.append(q.rule if strength == "strong" else None)
            slopes.append((name, n, 1 - a.exponent, q.slope))
    strong = [r for r in rules if r is not None]
    print(f"G4 {strong.count('unbounded')} of {len(strong)} strong pairs of {len(rules)}")
    assert len(rules) == 80 and "elsewhere" not in rules
    assert strong.count("unbounded") >= 0.95 * len(strong)


def _ellipse(ratio):
    """The hole of half axes 1 and 1 / ratio as a feature: a circle, or a polygon that turns 5 degrees at every corner."""
    if ratio == 1:
        return documents.circle("hole", 0, 0, 1, None)
    normal, b = np.radians(np.arange(0, 360, 5.0)), 1 / ratio
    t = np.arctan2(b * np.sin(normal), np.cos(normal))
    return {"name": "hole", "type": "polygon", "points": np.column_stack([np.cos(t), b * np.sin(t)]).tolist(), "material": None}


def _hole_peak(mesh, exact, quantity):
    """(points, triangles, values) with the exact field given on the outer square; lengths in mm."""
    p = np.asarray(mesh.nodes) * 1e3
    outer = np.flatnonzero(np.abs(p).max(axis=1) > 4 - 1e-9)
    mesh = Mesh(p, mesh.triangles, {"outer": outer}, {})
    if quantity == FLUX:
        t = exact.temperature(p[outer])
        s = solve_steady_heat(mesh, thermal_conductivity=1.0, prescribed_temperature=dict(zip(outer.tolist(), t.tolist())))
        return p, mesh.triangles, np.linalg.norm(s.heat_flux, axis=1)
    u = exact.displacement(p[outer], 1.0, 0.3)
    s = solve_elasticity(mesh, youngs_modulus=1.0, poisson_ratio=0.3, plane="stress",
                         prescribed_displacement={(int(i), c): float(u[j, c]) for j, i in enumerate(outer) for c in (0, 1)})
    return p, mesh.triangles, von_mises(s.stress, np.zeros(len(s.stress)))


def test_the_exact_field_of_the_elliptic_hole():
    """By central differences: harmonic and insulated at the rim; Navier's equations, a free rim, the known peaks."""
    p, h = np.array([[1.5, 0.4], [-0.3, 1.2], [2.0, -1.7]]), 1e-4
    for ratio in (1, 4):
        e = cases.Ellipse(1.0, 1 / ratio)
        shift = h * np.eye(2)
        second = [e.temperature(p + d) - 2 * e.temperature(p) + e.temperature(p - d) for d in shift]
        assert np.abs(sum(second)).max() < 1e-5 * max(np.abs(s).max() for s in second)

        def stress(at, e=e):
            g = np.stack([(e.displacement(at + d, 1.0, 0.3) - e.displacement(at - d, 1.0, 0.3)) / (2 * h) for d in shift], axis=2)
            x, y, xy = g[:, 0, 0], g[:, 1, 1], g[:, 0, 1] + g[:, 1, 0]
            return np.column_stack([x + 0.3 * y, y + 0.3 * x, 0.35 * xy]) / 0.91
        far, tip, side = (stress(np.array([q])) for q in ([300.0, 200.0], [1.0 + 2e-4, 0.0], [0.0, 1 / ratio + 2e-4]))
        assert far == pytest.approx(np.array([[0, 1, 0]]), abs=1e-3)
        assert tip[0, 1] == pytest.approx(1 + 2 * ratio, rel=2e-2) and abs(tip[0, 0]) < 0.05 * ratio
        assert side[0, 0] == pytest.approx(-1, abs=5e-3) and abs(side[0, 1]) < 5e-3
        d = [(stress(p + s) - stress(p - s)) / (2 * h) for s in shift]
        balance = np.column_stack([d[0][:, 0] + d[1][:, 2], d[0][:, 2] + d[1][:, 1]])
        assert np.abs(balance).max() < 1e-3 * max(np.abs(x).max() for x in d)
        ends = e.temperature(np.array([[1.0 + 1e-6, 1e-5], [1.0 + 1e-6, -1e-5]]))
        assert abs(np.diff(ends)[0]) / 2e-5 == pytest.approx(1 + ratio, rel=1e-3)


def test_g5_a_finite_peak_is_never_called_unlimited():
    found = []
    for ratio in (1, 2, 4, 8):
        exact = cases.Ellipse(1.0, 1 / ratio)
        for size in (1.0, 0.5, 0.25):
            doc = read(documents.elastic([_ellipse(ratio)], {"left": CLAMPED}, {}, size=size, box=(-4, 4, -4, 4)))
            rc = region_complex(doc)
            mesh = build_region_mesh_03(doc)[0]
            fine = split_mesh(mesh, document_circles(rc))
            for quantity, field, true in ((FLUX, "heat flux", 1 + ratio), (STRESS, "stress", 1 + 2 * ratio)):
                listed = [ListedPoint(tuple(1e3 * c for c in q.position), q.place, q.strength, q.exponent)
                          for q in listed_points(doc, "stress", rc) if max(map(abs, q.position)) < 2e-3]
                q = judge(quantity, listed, *(_hole_peak(m, exact, quantity) for m in (mesh, fine)))
                assert q.rule != "unbounded"
                assert q.rule == "elsewhere" if ratio == 1 else q.rule == "elsewhere" or q.point.strength == "weak"
                found.append((abs(1 - q.values[0] / true), q.change))
    poor, settled = [c for e, c in found if e > 0.20], [e for e, c in found if c <= CHANGE_LIMIT]
    print(f"G5 {len(found)} pairs, {len(poor)} with an error above 20 %; {len(settled)} settled, largest error {max(settled):.3f}")
    assert len(found) == 24 and sum(c > CHANGE_LIMIT for c in poor) >= 0.95 * len(poor)
    assert len(settled) >= 20 and sum(e < 0.15 for e in settled) >= 0.95 * len(settled)


@pytest.mark.parametrize("cells", [4, 8, 16])
def test_g5_a_clamped_end_without_a_poisson_ratio_is_bounded(cells):
    entry = check(documents.elastic_rectangle((2 * cells, cells), {"left": {"x": "0 m", "y": "0 m"}},
                                              {"right": ["0 Pa", "1 MPa"]}, (4, 1), nu=0.0))
    assert entry["von_mises_stress_peak"]["rule"] == "elsewhere" and entry["listed_points"] == []


def test_g5_an_inclusion_of_the_same_material_is_no_corner():
    d = documents.elastic([documents.rect("inclusion", -2, -2, 4, 4, "soft")], {"left": {"x": "0 mm"}, "bottom": {"y": "0 mm"}},
                          {"right": ["1 MPa", "0 Pa"]}, soft=True)
    assert len(check(d)["listed_points"]) == 4
    d["materials"]["soft"] = documents.STEEL
    entry = check(d)
    assert entry["listed_points"] == [] and entry["von_mises_stress_peak"]["rule"] == "elsewhere"


# ----------------------------------------------------------------------------- G6, G16

MATERIALS = {("stress", "steel"): documents.E_STEEL, ("stress", "soft"): documents.E_SOFT, ("stress", "own"): (200e9, 0.3),
             ("heat flux", "own"): 1.0, ("heat flux", "steel"): 10.0, ("heat flux", "soft"): 1.0}


def same_list(found, wanted, field, scale):
    """Position by position, and the sectors in either sense of rotation."""
    assert len(found) == len(wanted)
    for position, sectors in wanted:
        near = [q for q in found if math.dist(q.position, [scale * c for c in position]) < 1e-9 * scale]
        assert len(near) == 1, position
        expected = [(a, MATERIALS[field, m]) for a, m in sectors]
        own = [(pytest.approx(a, abs=1e-5), k) for a, k in near[0].sectors]
        assert expected in (own, own[::-1]), position


@pytest.mark.parametrize("name", list(documents.UNBOUNDED))
def test_g6_g16_documents_with_a_peak_without_limit(name):
    d, places, wanted = documents.UNBOUNDED[name]
    result = solved(d)
    entry = result.summary()["mesh_check"]
    q = peak(entry)
    scale = 1.0 if d["mesh"].get("subdivision_count") else 1e-3
    assert q["rule"] == "unbounded" and q["point"]["strength"] == "strong"
    assert min(math.dist(q["point"]["position"]["values"], [scale * c for c in p]) for p in places) < 1e-9 * scale
    assert "has no upper limit" in entry["statement"] and "Do not refine the mesh for this number" in entry["statement"]
    assert ("Use K_I and K_II in crack_tip" in entry["statement"]) == ("crack" in name)
    (warning,) = warned(result, "W-PEAK-UNBOUNDED")
    assert "next, try" not in warning["message"] and warning["message"] in entry["statement"]
    field = "stress" if "von_mises_stress_peak" in entry else "heat flux"
    same_list(listed_points(read(d), field), wanted, field, scale)


@pytest.mark.parametrize("load, rules", [(["0 Pa", "1 MPa"], ("unbounded", "at_point")), (None, ("unbounded", "at_point")),
                                         (["1 MPa", "0 Pa"], ("elsewhere",))], ids=["bent", "heated", "pulled"])
def test_g6_g16_a_strip_of_two_layers(load, rules):
    """Pulled, the largest stress is about 1.2 heights away from the clamped end; the list names the ends all the same."""
    d = documents.strip(load)
    q = check(d)["von_mises_stress_peak"]
    assert q["rule"] in rules
    same_list(listed_points(read(d), "stress"), documents.STRIP_POINTS, "stress", 1e-3)


@pytest.mark.parametrize("radius", [1, 3])
def test_g6_fillets(radius):
    """A true arc has no corner. Of 24 straight sides each corner turns by 3.75 degrees: its stress has no limit, but grows so
    slowly (L = 0.96) that the peak gets the words of a weak corner and never the code. The list
    has the 23 corners between the sides, the two where the arc begins and ends, and the two ends of the support."""
    d = documents.fillet(radius, arc=True)
    entry = check(d)
    assert entry["von_mises_stress_peak"]["rule"] == "elsewhere" and len(entry["listed_points"]) == 2
    entry = check(documents.fillet(radius, arc=False))
    q = entry["von_mises_stress_peak"]
    assert q["rule"] == "at_point" and q["point"]["strength"] == "weak" and len(entry["listed_points"]) == 27
    assert "grows slowly; a finer mesh does not settle it" in entry["statement"]


# ----------------------------------------------------------------------------- G9 to G12

HOLE = documents.elastic([documents.circle("hole", 0, 0, 3, None)], {"left": CLAMPED}, {"right": ["1 MPa", "0 Pa"]}, size=2.0)
HEAT = documents.heat([documents.CUT, documents.circle("disc", -5, -5, 2, "soft")], soft=True,
                      prescribed_temperature={"left": "300 K"}, inward_heat_flux={"bottom": "5 W/m^2"})


def test_g9_a_region_document_in_metres():
    metres = copy.deepcopy(HOLE)
    metres["geometry"]["components"]["c"].update(length_unit="m", domain={k: v / 1000 for k, v in dict(
        xmin=-10, xmax=10, ymin=-10, ymax=10).items()}, features=[documents.circle("hole", 0, 0, 0.003, None)])
    a, b = check(HOLE), check(metres)
    drop = lambda e: {k: v for k, v in e.items() if k not in ("solve_seconds", "next_step", "statement")}     # noqa: E731
    assert drop(a) == drop(b)


def _split(p, t, centre, radius):
    """Every triangle in four, one at a time; an edge between two nodes of the circle, on one triangle or two regions, bends."""
    p, t, new, out = [tuple(x) for x in p.tolist()], t.tolist(), {}, []
    seen: dict = {}
    for i, tri in enumerate(t):
        for e in range(3):
            seen.setdefault(frozenset((tri[e], tri[(e + 1) % 3])), []).append(i)

    def middle(a, b):
        key = frozenset((a, b))
        if key not in new:
            x, y = (p[a][0] + p[b][0]) / 2 - centre[0], (p[a][1] + p[b][1]) / 2 - centre[1]
            rim = all(abs(math.hypot(p[k][0] - centre[0], p[k][1] - centre[1]) - radius) < 1e-9 * radius for k in (a, b))
            if rim and (len(seen[key]) == 1 or len({kinds[i] for i in seen[key]}) == 2):
                s = radius / math.hypot(x, y)
                x, y = s * x, s * y
            new[key] = len(p)
            p.append((x + centre[0], y + centre[1]))
        return new[key]
    kinds = _split.kinds
    for a, b, c in t:
        ab, bc, ca = middle(a, b), middle(b, c), middle(c, a)
        out += [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
    return np.array(p), np.array(out), np.repeat(kinds, 4)


@pytest.mark.parametrize("d", [HOLE, HEAT], ids=["elastic", "heat"])
def test_g10_g11_the_results_stay_and_the_change_is_that_of_a_mesh_split_here(d):
    on, off, absent = (solved({**d, "results": r}) for r in ({"mesh_check": True}, {"mesh_check": False}, {}))
    raw = {k: np.asarray(v).tobytes() for k, v in fields(on).items()}
    for other in (off, absent):
        assert {k: np.asarray(v).tobytes() for k, v in fields(other).items()} == raw
        assert "mesh_check" not in other.summary()
    a, entry = fields(on), on.summary()["mesh_check"]
    p, t = a["node_coordinates"], a["triangles"]
    centre, radius = ((0, 0), 3e-3) if d is HOLE else ((-5e-3, -5e-3), 2e-3)
    inside = np.hypot(*(p[t].mean(axis=1) - centre).T) < radius
    _split.kinds = inside
    p2, t2, inside2 = _split(p, t, centre, radius)
    edges = np.sort(np.concatenate([t2[:, [0, 1]], t2[:, [1, 2]], t2[:, [2, 0]]]), axis=1)
    edges, count = np.unique(edges, axis=0, return_counts=True)
    outline = edges[count == 1]
    on_side = lambda axis, value: outline[(np.abs(p2[outline][:, :, axis] - value) < 1e-9).all(axis=1)]        # noqa: E731
    left, right, bottom = on_side(0, -0.01), on_side(0, 0.01), on_side(1, -0.01)
    mesh = Mesh(p2, t2, {"left": np.unique(left), "right": np.unique(right), "bottom": np.unique(bottom)},
                {"left": left, "right": right, "bottom": bottom}, regions=inside2.astype(int), region_names=["out", "in"])
    n = len(p)
    if d is HOLE:
        s = solve_elasticity(mesh, youngs_modulus=200e9, poisson_ratio=0.3, plane="strain", traction={"right": (1e6, 0.0)},
                             prescribed_displacement={(int(i), c): 0.0 for i in mesh.boundary["left"] for c in (0, 1)})
        plain = np.linalg.norm(a["displacement"] - s.displacement[:n], axis=1).max() / np.linalg.norm(s.displacement, axis=1).max()
        assert entry["displacement_change_with_rigid_motion"] == pytest.approx(plain, rel=0, abs=1e-12)
        values = [von_mises(x, 0.3 * (x[:, 0] + x[:, 1])) for x in (a["stress"], s.stress)]
    else:
        s = solve_steady_heat(mesh, thermal_conductivity={"out": 10.0, "in": 1.0}, inward_heat_flux={"bottom": 5.0},
                              prescribed_temperature={int(i): 300.0 for i in mesh.boundary["left"]})
        span = max(s.temperature.max(), 300) - min(s.temperature.min(), 300)
        change = np.abs(a["temperature"] - s.temperature[:n]).max() / span
        assert entry["temperature_change"] == pytest.approx(change, rel=0, abs=1e-12)
        values = [np.linalg.norm(x, axis=1) for x in (a["heat_flux"], s.heat_flux)]
    q = peak(entry)
    assert (q["value"]["value"], q["second_value"]["value"]) == pytest.approx([v.max() for v in values], rel=1e-12)


def test_g12_the_split_mesh():
    d = documents.elastic([documents.CUT, documents.circle("bore", -5, -5, 2, None), documents.rect("bar", -10, 2, 6, 4, "soft")],
                          {"left": CLAMPED}, {"right": ["1 MPa", "0 Pa"]}, soft=True, selections={"rim": {"boundary": {"of": "bore"}}})
    doc = read(d)
    mesh = build_region_mesh_03(doc)[0]
    circles = document_circles(region_complex(doc))
    assert circles == [((-5e-3, -5e-3), 2e-3, None)]
    flat, fine = split_mesh(mesh), split_mesh(mesh, circles)

    def area(m):
        q = np.asarray(m.nodes)[np.asarray(m.triangles)]
        a = ((q[:, 1, 0] - q[:, 0, 0]) * (q[:, 2, 1] - q[:, 0, 1]) - (q[:, 1, 1] - q[:, 0, 1]) * (q[:, 2, 0] - q[:, 0, 0])) / 2
        assert a.min() > 0
        return np.bincount(m.regions, a)
    length = lambda m, e: np.linalg.norm(np.diff(np.asarray(m.nodes)[np.asarray(e)], axis=1)[:, 0], axis=1).sum()          # noqa: E731
    assert area(flat) == pytest.approx(area(mesh), rel=1e-12)
    tables = ("boundary_edges", "selection_edges", "provenance_edges")
    for table in tables:
        for name, e in (getattr(mesh, table) or {}).items():
            own = getattr(flat, table)[name]
            assert len(own) == 2 * len(e) and length(flat, own) == pytest.approx(length(mesh, e), rel=1e-12)
    for m in (flat, fine):
        assert np.array_equal(np.asarray(m.nodes)[:len(mesh.nodes)], mesh.nodes) and len(m.triangles) == 4 * len(mesh.triangles)
        assert all(set(mesh.boundary[k]) <= set(m.boundary[k]) for k in mesh.boundary)
    rim, before = (np.asarray(m.selection_edges["rim"]) for m in (fine, mesh))
    r = np.hypot(*(np.asarray(fine.nodes)[np.unique(rim)] + 5e-3).T)
    assert np.abs(r / 2e-3 - 1).max() < 1e-12
    chord = np.linalg.norm(np.diff(np.asarray(mesh.nodes)[before], axis=1)[:, 0], axis=1)
    half = np.arcsin(chord / 4e-3)                                               # half the angle of each first side
    assert length(fine, rim) == pytest.approx(2 * 4e-3 * np.sin(half / 2).sum(), rel=1e-12)
    assert np.unique(rim).tolist() == sorted(np.unique(rim)) and len(rim) == 2 * len(before)


# ----------------------------------------------------------------------------- G13, words, other documents

def test_g13_refusals():
    d = copy.deepcopy(HOLE)
    n = len(build_region_mesh_03(read(d))[0].triangles)
    d["mesh"]["element_count_limit"] = 4 * n - 1
    entry = check(d)                             # post hoc: registered as a refusal, which came after the document's own solve and lost it until 2026-12-24
    assert entry["verdict"] == "not_compared"
    assert f"the {n} triangles split in four, is above the limit of {4 * n - 1} triangles" in entry["statement"]
    d["mesh"]["element_count_limit"] = 4 * n
    assert check(d)["second_triangles"] == 4 * n
    axis = copy.deepcopy(HEAT)
    component = axis["geometry"]["components"]["c"]
    component.pop("depth")
    component.update(dimension="axisymmetric", domain=dict(xmin=0, xmax=10, ymin=0, ymax=10), features=[])
    axis["materials"].pop("soft")
    axis["physics"]["p"].update(prescribed_temperature={"bottom": "300 K"}, inward_heat_flux={"top": "5 W/m^2"})
    with pytest.raises(DocumentError, match="axisymmetric component takes no mesh check") as err:
        read(axis)
    assert err.value.path == "results.mesh_check"


def test_studio_refuses_the_key_on_a_heat_region_document():
    from fastapi.testclient import TestClient
    from simcase.studio import app
    d = json.loads((EXAMPLES / "thermal_regions.json").read_text(encoding="utf-8"))
    d["results"] = {**d.get("results", {}), "mesh_check": True}
    with TestClient(app) as client:
        for route in ("validate", "run"):
            reply = client.post(f"/api/thermal/{route}", json={"doc": d, "client_revision": 0, "request_seq": 0}).json()
            assert not reply["ok"] and reply["error"]["path"] == "results.mesh_check"


def test_a_peak_elsewhere_gets_its_own_warning_and_the_next_mesh():
    d = copy.deepcopy(HOLE)
    d["physics"]["p"]["prescribed_displacement"] = {"left": {"x": "0 mm"}, "bottom": {"y": "0 mm"}}
    result = solved(d)
    entry = result.summary()["mesh_check"]
    q = entry["von_mises_stress_peak"]
    assert q["rule"] == "elsewhere" and q["change"] > CHANGE_LIMIT and not q["settled"]
    assert 'next, try mesh.element_size "1 mm"' in entry["statement"] and entry["next_step"]["element_size"]["value"] == 1e-3
    assert "so a finer mesh there helps" in warned(result, "W-MESH-CHANGE")[-1]["message"]
    assert not warned(result, "W-PEAK-UNBOUNDED")


def test_the_advice_for_a_peak_at_a_small_hole_settles_it():
    """The least number of sides of a small circle hides the peak from mesh.element_size: 1 mm for 4 mm changes it by 4 %."""
    d = documents.elastic([documents.circle("hole", 0, 0, 1, None)], {"left": {"x": "0 mm"}, "bottom": {"y": "0 mm"}},
                          {"right": ["1 MPa", "0 Pa"]})
    entry = check(d)
    assert entry["von_mises_stress_peak"]["change"] > 0.10 and "next_step" in entry
    first, changes = entry["triangles"], [entry["von_mises_stress_peak"]["change"]]
    assert 'next, halve the triangles at the peak: "0.24 mm" as the element_size of the feature there' in entry["statement"]
    while "next_step" in entry and len(changes) < 3:
        size = entry["next_step"]["element_size_at_peak"]["value"]
        d["mesh"]["controls"] = [{"select": "hole", "element_size": f"{size * 1e3:.2g} mm"}]
        entry = check(d)
        changes.append(entry["von_mises_stress_peak"]["change"])
    print("changes of the peak as the advice is followed:", [round(c, 3) for c in changes], entry["triangles"], "for", first)
    assert entry["von_mises_stress_peak"]["settled"] and entry["triangles"] < 2 * first       # mesh.element_size alone needs 16 times


def test_materials_from_the_library_and_a_table():
    heat = dict(prescribed_temperature={"left": "300 K"}, inward_heat_flux={"top": "5 W/m^2"})
    get = lambda name: {q["place"]: q for q in check(documents.heat([documents.rect("i", -2, -2, 4, 4, name)], **heat))[   # noqa: E731
        "listed_points"]}["the corner of the material interface"]
    assert get("physmat:Si")["exponent"] == pytest.approx(
        heat_exponent([(math.pi / 2, 14.8), (1.5 * math.pi, 1.0)], None).value, abs=1e-9)
    assert get("physmat:copper_vs_temperature")["strength"] == "unknown"


def test_a_second_solve_that_fails_keeps_the_result(monkeypatch):
    d = copy.deepcopy(HOLE)
    plain = solved({**d, "results": {}})

    second = rectangle_mesh_check._second

    def fails(*_a):
        raise MemoryError()
    monkeypatch.setattr(rectangle_mesh_check, "_second", lambda _solve, *args: second(fails, *args))
    result = solved(d)
    entry, (warning,) = result.summary()["mesh_check"], warned(result, "W-MESH-CHANGE")
    assert entry == {"checked": False, "verdict": "not_compared", "statement": warning["message"]}
    assert warning["message"] == "the mesh was not checked: the second solve failed: not enough memory"
    assert all(np.array_equal(value, fields(result)[key]) for key, value in fields(plain).items())
