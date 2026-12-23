# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Arcs of cut circles and of paths under ``mesh.controls`` (docs/packages/simcase/geometry_engine.md).

A refined arc must follow its circle: until 2026-12-23 the mesher split its first chords, and the stress at the corners of that
polygon grew with every refinement (an edge notch: 4.65 S at 0.0125 mm for 3.06 S). Gates, registered before the code: the peak
stress of a notch and of a path fillet within 3 % of the reference and without growth; every node on the arc within the sagitta
of the finest step; an inclusion cut by the outline; one document each of heat, elasticity, magnetics, flow and modes; a
conforming Delaunay mesh; the limits count the new sides; documents without a smaller size keep their points."""

import copy
import math
from pathlib import Path
import sys

import numpy as np
import pytest

from galerkin.elasticity import solve_elasticity
from simcase import Document, DocumentError, build_domain, build_mesh, run
from simcase.mesh_limits import MeshLimitError
from simcase.thermal_regions import build_region_mesh_03

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "meshine"))
from delaunay_check import violations  # noqa: E402

HALF = 10.0
NOTCH = {"name": "cut", "type": "circle", "cx": 0, "cy": -HALF, "r": 1, "material": None}
#: a shoulder: everything right of x = 0 above y = 0 removed, its corner rounded with r = 1 by a quarter arc
SHOULDER = {"name": "cut", "type": "path", "start": [HALF, 0], "material": None, "segments": [
    {"line": [HALF, HALF]}, {"line": [0, HALF]}, {"line": [0, 1]}, {"arc": {"center": [1, 1], "to": [1, 0], "ccw": True}}]}


#: the arc's own name
ARC = {"circle": "cut.boundary", "path": "cut.s4"}


def near(h, select="cut.boundary"):
    return {"select": select, "near": f"{h} mm", "far": "2 mm", "refinement_distance": "3 mm"}


def count(n, select="cut.boundary"):
    return {"select": select, "circle_segment_count": n}


def document(features, controls=(), size=2, materials=("steel",), physics=None, **mesh):
    values = {"thermal_conductivity": "1 W/(m K)"}
    return {"openphysics": "0.3", "name": "arc", "geometry": {"version": 1, "components": {"c": {
        "dimension": "2d", "length_unit": "mm", "depth": None, "background": {"material": materials[0]},
        "domain": {"xmin": -HALF, "xmax": HALF, "ymin": -HALF, "ymax": HALF}, "features": copy.deepcopy(list(features))}}},
        "materials": {m: values for m in materials},
        "physics": physics or {"heat": {"type": "thermal.steady2d", "prescribed_temperature": {"left": "300 K"}}},
        "mesh": {"element_size": f"{size} mm", **({"controls": list(controls)} if controls else {}), **mesh}}


def meshed(*args, **kwargs):
    doc = Document.from_dict(document(*args, **kwargs))
    doc.validate()
    return build_region_mesh_03(doc)[0]


def arc_nodes(points, triangles, centre, radius=1.0, tolerance=0.03):
    """(radii, turns): of the mesh nodes on the circle (mm), their distance from the centre, and of the edges between them the
    angle each takes, in radians. Only edges with a triangle on one side, or between two regions, are given by the caller."""
    edges, n = np.unique(np.sort(triangles[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0, return_counts=True)
    r = np.hypot(*(points - centre).T)
    on = (r > radius * (1 - tolerance)) & (r < radius * (1 + 1e-6))              # the straight sides leave the circle outwards
    edges = edges[(n == 1) & on[edges].all(axis=1)]
    a = np.arctan2(*(points - centre).T[::-1])[edges]
    turn = np.abs((a[:, 0] - a[:, 1] + math.pi) % (2 * math.pi) - math.pi)
    return r[np.unique(edges)], turn


def millimetres(mesh):
    return np.asarray(mesh.nodes) * 1000


def peak(feature, controls):
    """Largest von Mises stress at the centroids over the tension S on the right side; the left side slides."""
    mesh = meshed([feature], controls)
    left = np.unique(mesh.boundary["left"])
    held = {**{(int(i), 0): 0.0 for i in left}, (int(left[np.argmax(mesh.nodes[left, 1])]), 1): 0.0}
    s = solve_elasticity(mesh, youngs_modulus=2e11, poisson_ratio=0.3, plane="stress", prescribed_displacement=held,
                         traction={"right": [1e6, 0.0]}).stress
    return float(np.sqrt(s[:, 0]**2 - s[:, 0] * s[:, 1] + s[:, 1]**2 + 3 * s[:, 2]**2).max()) / 1e6


@pytest.mark.parametrize("name, feature", [("notch", NOTCH), ("shoulder", SHOULDER)])
def test_the_peak_stress_settles_with_refinement(name, feature):
    arc = ARC[feature["type"]]
    reference = peak(feature, [count(512, arc), near(0.0125, arc)])
    found = [peak(feature, [near(h, arc)]) for h in (0.1, 0.05, 0.025, 0.0125)]
    print(f"{name}: reference {reference:.3f} S; near 0.1 to 0.0125 mm {', '.join(f'{p:.3f}' for p in found)}")
    assert max(abs(p / reference - 1) for p in found) <= 0.03
    if name == "notch":                       # a semicircular notch in a half plane: 3.065 S; here the plate is 20 r wide
        assert reference == pytest.approx(3.065, rel=0.03)


@pytest.mark.parametrize("controls, step", [
    ([near(0.1)], 0.05), ([count(200)], 2 * math.pi / 200), ([count(24), near(0.1)], 0.05),
    ([{"select": "ring", "element_size": "0.1 mm"}], 0.05)])
def test_the_nodes_of_a_refined_arc_lie_on_its_circle(controls, step):
    ring = {"name": "ring", "type": "circle", "cx": 0, "cy": -HALF, "r": 2, "material": "steel"}
    for feature, centre in ((NOTCH, (0, -HALF)), (SHOULDER, (1, 1))):
        features = [ring, feature] if "ring" in str(controls) else [feature]
        if feature is SHOULDER and len(features) == 2:
            features[0] = {**ring, "cx": 1, "cy": 1}
        own = [{**c, "select": ARC[feature["type"]]} if c["select"] == "cut.boundary" else c for c in controls]
        mesh = meshed(features, own)
        radius, turn = arc_nodes(millimetres(mesh), mesh.triangles, np.array(centre))
        assert 0 <= 1 - radius.min() <= 1 - math.cos(step / 2) and radius.max() <= 1 + 1e-9
        assert len(turn) and turn.max() <= step * (1 + 1e-9), (feature["type"], turn.max())


def test_an_inclusion_cut_by_the_outline():
    disc = {**NOTCH, "material": "insert"}
    doc = Document.from_dict(document([disc], [near(0.1)], materials=("steel", "insert")))
    doc.validate()
    mesh = build_region_mesh_03(doc)[0]
    p, inside = millimetres(mesh), np.asarray(mesh.regions) == list(mesh.region_names).index("cut")
    radius, turn = arc_nodes(p, mesh.triangles[inside], np.array([0, -HALF]))
    assert radius.min() >= math.cos(0.025) and turn.max() <= 0.05 * (1 + 1e-9)
    assert violations(mesh) == (0, 0)
    a, b, c = (p[mesh.triangles[inside][:, i]] for i in range(3))
    area = 0.5 * np.abs((b - a)[:, 0] * (c - a)[:, 1] - (b - a)[:, 1] * (c - a)[:, 0]).sum()
    assert area == pytest.approx(math.pi / 2, rel=1e-3)                                    # the 16-gon: 2.6 % too small


def test_a_grading_toward_a_point_refines_only_there():
    """The steps follow the size along the arc: fine at the end next to the selected edge, as before at the other."""
    pin = {"name": "pin", "type": "rect", "x": -1.3, "y": -HALF, "w": 0.2, "h": 0.2, "material": "steel"}
    mesh = meshed([NOTCH, pin], [{"select": "pin", "near": "0.02 mm", "far": "2 mm", "refinement_distance": "2 mm"}])
    p = millimetres(mesh)
    r, turn = arc_nodes(p, mesh.triangles, np.array([0, -HALF]))
    assert r.min() >= 1 - 1e-6 or 1 - r.min() < 1 - math.cos(turn.max() / 2) + 1e-9
    assert turn.min() < 0.12 and turn.max() > 0.3
    assert violations(mesh) == (0, 0)


def test_the_mesh_stays_conforming_delaunay():
    for feature in (NOTCH, SHOULDER):
        for h in (0.4, 0.1, 0.02):
            assert violations(meshed([feature], [near(h, ARC[feature["type"]])])) == (0, 0)


def test_arcs_without_a_smaller_size_keep_their_points():
    """The flat-block rule's share, evenly spaced; also with a size or a grading that is no smaller than the mesh's own."""
    for size in (4, 1, 0.3):
        n = max(16, int(4 * math.pi / size))
        for controls in ([], [{"select": {"material": "steel"}, "element_size": f"{size} mm"}], [near(size)] if size >= 2 else []):
            doc = Document.from_dict(document([NOTCH], controls, size))
            domain = build_domain(doc)[0]
            (_name, (outer, *holes), _size), = domain._pending
            arc = np.asarray(outer)[np.abs(np.hypot(*(np.asarray(outer) - [0, -1e4]).T) - 1e3) < 1e-6]
            assert not holes and len(arc) == math.ceil(n / 2) + 1, (size, controls)


KINDS = {
    "heat": {"heat": {"type": "thermal.steady2d", "prescribed_temperature": {"left": "300 K"},
                      "inward_heat_flux": {"right": "10 W/m^2"}}},
    "elasticity": {"solid": {"type": "mechanics.elasticity2d", "plane": "strain", "traction": {"right": ["1 MPa", "0 Pa"]},
                             "prescribed_displacement": {"left": {"x": "0 mm", "y": "0 mm"}}}},
    "magnetics": {"field": {"type": "em.magnetostatics2d", "conductors": {"wire": {"region": "wire", "current": "10 A"}},
                            "prescribed_magnetic_vector_potential": {"left": "0 Wb/m", "right": "0 Wb/m"}}},
    "flow": {"flow": {"type": "flow.stokes2d", "prescribed_velocity": {
        "bottom": ["0 mm/s", "0 mm/s"], "top": ["0 mm/s", "0 mm/s"], "outer": ["0 mm/s", "0 mm/s"], "left": ["1 mm/s", "0 mm/s"]},
        "traction": {"right": ["0 Pa", "0 Pa"]}}}}
MATERIAL = {"heat": {"thermal_conductivity": "1 W/(m K)"}, "elasticity": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3},
            "magnetics": {"relative_permeability": 1}, "flow": {"dynamic_viscosity": "1 Pa s"}}


@pytest.mark.parametrize("kind", list(KINDS))
def test_every_kind_on_regions_meshes_the_refined_arc(kind):
    features = [{**NOTCH, "material": None}]
    if kind == "magnetics":
        features.append({"name": "wire", "type": "rect", "x": -1, "y": 3, "w": 2, "h": 2, "material": "steel"})
    d = document(features, [near(0.2)], physics=KINDS[kind])
    d["materials"] = {"steel": MATERIAL[kind]}
    result = run(Document.from_dict(d), verbose=False)
    coarse = run(Document.from_dict({**d, "mesh": {"element_size": "2 mm"}}), verbose=False).summary()["diagnostics"]
    assert [x["message"].split("'")[1] for x in coarse if x["code"] == "I-CIRCLE-SIDES"] == ["cut"]
    arrays = result.fields if hasattr(result, "fields") else result.arrays() if callable(getattr(result, "arrays", None)) \
        else result._raw_arrays()
    p, t = np.asarray(arrays["node_coordinates"]) * 1000, np.asarray(arrays["triangles"])[:, :3]
    radius, turn = arc_nodes(p, t, np.array([0, -HALF]))
    assert radius.min() >= math.cos(0.05) - 1e-12 and 0 < turn.max() <= 0.1 * (1 + 1e-9)


def test_the_radial_grading_of_a_modes_document_refines_a_cut_core():
    d = {"openphysics": "0.3", "name": "half core", "geometry": {"version": 1, "components": {"c": {
        "dimension": "2d", "length_unit": "um", "depth": None, "background": {"material": "clad"},
        "domain": {"xmin": -10, "xmax": 10, "ymin": 0, "ymax": 10},
        "features": [{"name": "core", "type": "circle", "cx": 0, "cy": 0, "r": 1, "material": "core"}]}}},
        "materials": {"core": {"refractive_index": 1.45}, "clad": {"refractive_index": 1.44}},
        "physics": {"em1": {"type": "em.modes2d", "formulation": "scalar", "vacuum_wavelength": "1.55 um", "mode_count": 1,
                            "boundary": dict.fromkeys(("left", "right", "top", "bottom"), "pec")}},
        "mesh": {"element_size": "2 um", "grading": {"position": ["0 um", "0 um"], "near": "0.1 um", "far": "2 um",
                                                     "refinement_distance": "20 um"}}}
    tri = build_mesh(Document.from_dict(d)).tri
    p = np.asarray(tri.nodes) * 1e6
    core = np.asarray(tri.regions) == list(tri.region_names).index("core")
    radius, turn = arc_nodes(p, np.asarray(tri.triangles)[core], np.zeros(2))
    h = 0.1 + 1.9 / 20                                                                     # the grading's size at r = 1
    assert radius.min() >= math.cos(h / 4) and turn.max() <= h / 2 * (1 + 1e-6)


def test_the_limits_count_the_new_sides():
    d = document([NOTCH], [near(0.01)])
    doc = Document.from_dict(d)
    domain = build_domain(doc)[0]
    sides = sum(len(loop) for _n, loops, _s in domain._pending for loop in loops)
    assert sides > 600                                                                     # pi r / (h / 2) = 628
    from simcase import views
    from simcase.geometry import _domain_from_regions
    from simcase.thermal_regions import handoff_03
    canonical = views.region_mesh(handoff_03(doc)).canonical
    with pytest.raises(MeshLimitError):
        _domain_from_regions(canonical, max_input_vertices=600)
    assert _domain_from_regions(canonical, max_input_vertices=sides)[3] == sides
    with pytest.raises(DocumentError, match=r"the arc of \['cut.boundary'.*needs \d+ steps.*more than 20000"):
        build_domain(Document.from_dict(document([NOTCH], [near(0.0001)])))


# ----------------------------------------------------------------------------- the fewest sides

HOLE = {"name": "hole", "type": "circle", "cx": 0, "cy": 0, "r": 1, "material": None}


def few_sides(doc):
    return [d.message for d in doc.diagnostics if d.code == "I-CIRCLE-SIDES"]


def outline_sides(mesh, centre):
    return len(arc_nodes(millimetres(mesh), mesh.triangles, np.array(centre))[1])


@pytest.mark.parametrize("features, controls, size, noted", [
    ([HOLE], [], 2, ["hole"]), ([HOLE], [], 0.75, ["hole"]), ([HOLE], [], 0.73, []), ([NOTCH], [], 2, ["cut"]),
    ([HOLE, NOTCH], [], 2, ["cut", "hole"]), ([HOLE], [near(0.1, "hole.boundary")], 2, []),
    ([HOLE], [near(0.5, "hole.boundary")], 2, ["hole"]), ([HOLE], [count(16, "hole.boundary")], 2, []),
    ([NOTCH], [near(0.1)], 2, []), ([{**HOLE, "r": 5}], [], 2, [])])
def test_a_circle_with_the_fewest_sides_is_reported_once(features, controls, size, noted):
    doc = Document.from_dict(document(features, controls, size))
    for _ in range(2):                                                                     # a second run adds none
        result = run(doc, verbose=False)
    found = few_sides(doc)
    assert sorted(m.split("'")[1] for m in found) == noted
    assert all(d.severity == "info" and d.path == "mesh.element_size" for d in doc.diagnostics if d.code == "I-CIRCLE-SIDES")
    if features == [HOLE] and not (controls and "circle_segment_count" in controls[0]):
        assert (outline_sides(result.mesh, (0, 0)) == 16) == bool(noted)                   # what it says is true
    if noted == ["hole"]:
        assert "radius 1 mm" in found[0] and "above 0.739 mm" in found[0]


def test_a_radius_that_moves_is_reported_once():
    from simcase.thermal_regions import mesh_diagnostics_03
    doc = Document.from_dict(document([HOLE]))
    doc.validate()
    for r in (1, 1.01, 1.02):
        other = Document.from_dict(document([{**HOLE, "r": r}]))
        run(other, verbose=False)
        mesh_diagnostics_03(doc, "geometry.components.c", few_sides(other))
    assert len(few_sides(doc)) == 1


def test_a_circle_refined_on_one_arc_only_is_still_reported():
    """The bar's size acts on the arc inside it; the rest of the circle keeps the 16-gon's steps, and the note says so."""
    bar = {"name": "bar", "type": "rect", "x": 0, "y": -0.5, "w": 5, "h": 1, "material": "steel"}
    doc = Document.from_dict(document([bar, HOLE], [{"select": "bar", "element_size": "0.1 mm"}]))
    run(doc, verbose=False)
    assert [m.split("'")[1] for m in few_sides(doc)] == ["hole"]


# ----------------------------------------------------------------------------- the size of a void

SQUARE = {"name": "cut", "type": "rect", "x": -1, "y": -1, "w": 2, "h": 2, "material": None}


def edge_lengths(mesh, inside):
    """The lengths (mm) of the exterior edges whose midpoint ``inside`` (points in mm) accepts."""
    p = millimetres(mesh)
    edges, n = np.unique(np.sort(mesh.triangles[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0, return_counts=True)
    edges = edges[n == 1]
    edges = edges[inside(p[edges].mean(axis=1))]
    return np.linalg.norm(p[edges[:, 0]] - p[edges[:, 1]], axis=1)


@pytest.mark.parametrize("feature, perimeter", [(HOLE, 2 * math.pi), (NOTCH, math.pi), (SQUARE, 8.0)],
                         ids=["whole circle", "cut circle", "rectangle"])
def test_a_size_on_a_void_acts_on_its_edge(feature, perimeter):
    centre = np.array([feature.get("cx", 0), feature.get("cy", 0)])
    inside = lambda x: (np.abs(x - centre) < 1.01).all(axis=1) & (x[:, 1] > -HALF + 1e-9)   # noqa: E731
    name = feature["name"]
    control = meshed([feature], [{"select": name, "element_size": "0.1 mm"}])
    own = meshed([{**feature, "element_size": "0.1 mm"}])
    for mesh in (control, own):
        found = edge_lengths(mesh, inside)
        assert found.max() <= 0.05 * (1 + 1e-9) and found.sum() == pytest.approx(perimeter, rel=1e-3)
        assert violations(mesh) == (0, 0)
    larger = meshed([feature], [{"select": name, "element_size": "3 mm"}])                  # no smaller than the mesh's 2 mm
    assert np.array_equal(larger.nodes, meshed([feature]).nodes)


def test_a_size_on_a_buried_void_is_refused():
    big = {**HOLE, "name": "big", "r": 5}
    with pytest.raises(DocumentError, match="'?hole'?.*is void and no meshed region touches it") as err:
        Document.from_dict(document([big, HOLE], [{"select": "hole", "element_size": "0.1 mm"}])).validate()
    assert err.value.path == "mesh.controls[0].select"


# ----------------------------------------------------------------------------- the flat block

def flat(own=None, size=1, **mesh):
    """The notch in a flat block, whose shapes need a material: an insert of 1e-6 of the plate's modulus."""
    d = document([], size=size, materials=("steel", "insert"), **mesh)
    d["geometry"] = {"length_unit": "mm", "depth": None, "background": {"material": "steel"},
                     "domain": {"xmin": -HALF, "xmax": HALF, "ymin": -HALF, "ymax": HALF},
                     "shapes": [{**NOTCH, "material": "insert", **({"element_size": f"{own} mm"} if own else {})}]}
    doc = Document.from_dict(d)
    doc.validate()
    return build_region_mesh_03(doc)[0]


def test_a_cut_circle_of_a_flat_block_follows_the_size():
    found = []
    for own in (0.1, 0.05, 0.025, 0.0125):
        mesh = flat(own)
        inside = np.asarray(mesh.regions) == list(mesh.region_names).index("cut")
        p = millimetres(mesh)
        arc = p[:, 1] > -HALF + 1e-9
        r = np.hypot(p[:, 0], p[:, 1] + HALF)
        shared = np.intersect1d(np.unique(mesh.triangles[inside]), np.unique(mesh.triangles[~inside]))
        steps = np.diff(np.sort(np.arctan2(p[shared, 1] + HALF, p[shared, 0])))
        assert r[shared[arc[shared]]].min() >= math.cos(own / 4) - 1e-9 and steps.max() <= max(own / 2, math.pi / 64) * 1.0001
        left = np.unique(mesh.boundary["left"])
        held = {**{(int(i), 0): 0.0 for i in left}, (int(left[np.argmax(mesh.nodes[left, 1])]), 1): 0.0}
        s = solve_elasticity(mesh, youngs_modulus={n: 2e5 if n == "cut" else 2e11 for n in mesh.region_names}, poisson_ratio=0.3,
                             plane="stress", prescribed_displacement=held, traction={"right": [1e6, 0.0]}).stress[~inside]
        found.append(float(np.sqrt(s[:, 0]**2 - s[:, 0] * s[:, 1] + s[:, 1]**2 + 3 * s[:, 2]**2).max()) / 1e6)
    print("flat notch", found)                                       # with 128 sides: 3.06, 3.13, 3.15, 3.17, then 3.21
    assert max(abs(p / 3.065 - 1) for p in found) <= 0.03 and max(found[1:]) / min(found[1:]) <= 1.015


def test_the_polygon_of_a_flat_cut_circle_changes_only_below_its_first_sides():
    from simcase.geometry import _quad_segs, shape_polygon
    from simcase import views
    from simcase.thermal_regions import handoff_03

    def quarter(size, own=None, **mesh):
        d = document([], size=size, materials=("steel",), **mesh)
        d["geometry"] = {"length_unit": "mm", "depth": None, "background": {"material": "steel"},
                         "domain": {"xmin": -HALF, "xmax": HALF, "ymin": -HALF, "ymax": HALF},
                         "shapes": [{**NOTCH, "material": "steel", **({"element_size": f"{own} mm"} if own else {})}]}
        frame = views.region_mesh(handoff_03(Document.from_dict(d))).canonical
        return _quad_segs(frame, 0, [shape_polygon(s) for s in frame.shapes])
    assert [quarter(1), quarter(0.1), quarter(1, 0.1), quarter(0.05), quarter(1, 0.05)] == [32, 32, 32, 63, 63]
