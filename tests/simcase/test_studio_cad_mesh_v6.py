# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshing every CAD model from a PLC version 2 (cad_document_v6.md section 8), on PLCs built by hand
(tests/simcase/lib/cad_plc_v2.py) before the worker writes them."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent / "lib"))
from cad_plc_v2 import cylinder, hollow_box, parallelepiped, stacked  # noqa: E402

from simcase.studio import cad_mesh  # noqa: E402

SETTINGS = dict(h_mm=1.5, quality="practical", alpha=1.0)
DOC = dict(unit="mm", bodies=[], conditions=[])


@pytest.fixture
def mesher():
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled meshloom kernel required")


def test_point_triangle_distance_is_the_nearest_point_of_each_triangle():
    rng = np.random.default_rng(1)
    tri, x = rng.normal(size=(30, 3, 3)), rng.normal(size=(200, 3)) * 2
    exact = cad_mesh.point_triangle_distance(x, tri)
    u = np.linspace(0, 1, 151)
    U, V = np.meshgrid(u, u)
    keep = U + V <= 1
    U, V = U[keep], V[keep]
    sampled = np.full(len(x), np.inf)
    for t in tri:
        p = t[0] + U[:, None] * (t[1] - t[0]) + V[:, None] * (t[2] - t[0])
        sampled = np.minimum(sampled, np.sqrt(((x[:, None] - p[None]) ** 2).sum(-1)).min(1))
    # a sampled point is never nearer than the nearest point, and the sampling is 1/150 fine
    assert np.all(sampled >= exact - 1e-12) and np.all(sampled - exact < 0.02)


def test_winding_number_tells_inside_from_outside():
    c = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], float)
    quads = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]
    tri = np.array([[c[q[0]], c[q[k]], c[q[k + 1]]] for q in quads for k in (1, 2)])
    pts = np.random.default_rng(2).uniform(-0.5, 1.5, size=(3000, 3))
    truth = np.all((pts > 0) & (pts < 1), axis=1)
    assert np.array_equal(cad_mesh.winding_inside(pts, tri), truth)


def _distance_by_rows(x, tri):
    """The formula of cad_mesh.point_triangle_distance on (n, m, 3) arrays, as it was written until 2026-12-23."""
    a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
    ab, ac, p = b - a, c - a, x[:, None, :]
    d1, d2 = (ab * (p - a)).sum(-1), (ac * (p - a)).sum(-1)
    d3, d4 = (ab * (p - b)).sum(-1), (ac * (p - b)).sum(-1)
    d5, d6 = (ab * (p - c)).sum(-1), (ac * (p - c)).sum(-1)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2
    denom = va + vb + vc
    with np.errstate(divide="ignore", invalid="ignore"):
        v, w = np.where(denom != 0, vb / denom, 0.0), np.where(denom != 0, vc / denom, 0.0)
        q = a + v[..., None] * ab + w[..., None] * ac
        t = np.clip(d1 / np.where(d1 - d3 != 0, d1 - d3, 1), 0, 1)[..., None]
        q = np.where(((vc <= 0) & (d1 >= 0) & (d3 <= 0))[..., None], a + t * ab, q)
        t = np.clip(d2 / np.where(d2 - d6 != 0, d2 - d6, 1), 0, 1)[..., None]
        q = np.where(((vb <= 0) & (d2 >= 0) & (d6 <= 0))[..., None], a + t * ac, q)
        s = (d4 - d3) + (d5 - d6)
        t = np.clip((d4 - d3) / np.where(s != 0, s, 1), 0, 1)[..., None]
        q = np.where(((va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0))[..., None], b + t * (c - b), q)
    q = np.where(((d1 <= 0) & (d2 <= 0))[..., None], a, q)
    q = np.where(((d3 >= 0) & (d4 <= d3))[..., None], b, q)
    q = np.where(((d6 >= 0) & (d5 <= d6))[..., None], c, q)
    return np.sqrt(((p - q) ** 2).sum(-1)).min(axis=1)


@pytest.mark.parametrize("count", [1, 7, 300])
def test_distances_by_component_are_bit_for_bit_those_by_rows(count, monkeypatch):
    """Points in space, at corners and on edges, and triangles without area; the block size changes nothing."""
    rng = np.random.default_rng(count)
    tri = rng.normal(size=(count, 3, 3))
    tri[-1, 2] = tri[-1, 1]
    some = tri[rng.integers(0, count, 40)]
    x = np.concatenate([rng.normal(size=(400, 3)) * 2, some[:, 0], (some[:, 0] + some[:, 1]) / 2, some.mean(axis=1)])
    want = _distance_by_rows(x, tri)
    assert np.array_equal(cad_mesh.point_triangle_distance(x, tri), want)
    monkeypatch.setattr(cad_mesh, "_PAIRS", 1000)
    assert np.array_equal(cad_mesh.point_triangle_distance(x, tri), want)
    assert cad_mesh.point_triangle_distance(x[:0], tri).shape == (0,)


def test_estimate_integrates_the_size_field(mesher):
    """A 10 x 10 x 5 box with a mesh_size condition on its left face (x = 0): size(x) = min(h, s + x/2),
    so the integral of dV / size³ is W H ((1/s² - 1/h²) + (L - 2 (h - s)) / h³) for 2 (h - s) < L."""
    solid = stacked(side=False)
    plc = cad_mesh.Plc(solid)
    h, s = 2.0, 0.4
    doc = dict(unit="mm", bodies=[], conditions=[dict(id="bc1", kind="mesh_size", size=s, faces=["A/box/left"], unresolved=[])])
    sizes = cad_mesh.SizeField(doc, plc, h)
    # body A spans x in [0, 10] over 10 x 5; body B spans x in [2, 8] over 6 x 3, inside the zone up
    # to x = 2 (h - s) as well: the integral of dx / size³ from x0 to x1, times the cross-section
    def along(x0, x1):
        knee = 2 * (h - s)
        graded = (1 / (s + x0 / 2) ** 2 - 1 / (s + min(x1, knee) / 2) ** 2) if x0 < knee else 0.0
        return graded + max(0.0, x1 - max(x0, knee)) / h ** 3
    volumes, surfaces = (500 + 108) / h ** 3, sum(cad_mesh.surface_tetrahedra(plc, b, h) for b in plc.bodies)
    # the volume and surface terms at the size, and the face's excess over the size, apart from what the grading counts
    excess = 10 * 5 * along(0, 10) + 6 * 3 * along(2, 8) - volumes
    expected = cad_mesh.TETRAHEDRA_PER_BODY_VOLUME * volumes + surfaces + cad_mesh.TETRAHEDRA_PER_VOLUME * excess
    assert all(cad_mesh.surface_grading(plc, b, h) == 0.0 for b in plc.bodies)
    got = cad_mesh.estimate_tetrahedra(plc, sizes, limit=math.inf)
    assert got == pytest.approx(expected, rel=0.01)
    # a unit change scales the document sizes: 0.04 cm is the same field
    cm = dict(doc, unit="cm", conditions=[dict(doc["conditions"][0], size=0.04)])
    assert cad_mesh.SizeField(cm, plc, h).faces[0][0] == pytest.approx(s)
    # without a mesh_size face the estimate is exact: the volume and surface terms
    assert cad_mesh.estimate_tetrahedra(plc, cad_mesh.SizeField(DOC, plc, h)) == pytest.approx(
        cad_mesh.TETRAHEDRA_PER_BODY_VOLUME * volumes + surfaces)


def test_bodies_mesh_as_regions_and_the_node_split_follows_the_interfaces(mesher):
    solid = stacked()
    mesh = cad_mesh.build(solid, DOC, SETTINGS)
    assert mesh["bodies"] == ["A", "B", "C"]
    assert mesh["volumes_mm3"] == pytest.approx({"A": 500, "B": 108, "C": 150}, rel=1e-12)
    for bonded, ab in (({"~A|B"}, True), (set(), False)):
        split = cad_mesh.split_nodes(mesh, bonded)
        nodes = {b: set(np.unique(split["tetrahedra"][split["regions"] == i]).tolist()) for i, b in enumerate(split["bodies"])}
        # A and C meet only along an edge: never one node; A and B share their contact nodes only when bonded
        assert not nodes["A"] & nodes["C"] and not nodes["B"] & nodes["C"]
        assert bool(nodes["A"] & nodes["B"]) == ab
        contact = {b: split["sides"][b]["~A|B"] for b in "AB"}
        assert len(contact["A"]) == len(contact["B"]) > 0
        shared = set(np.unique(contact["A"]).tolist()) & set(np.unique(contact["B"]).tolist())
        assert (shared == set(np.unique(contact["A"]).tolist())) == ab
        # each side winds outward from its own body: opposite normals on the shared contact
        xyz = split["nodes_m"]
        normal = lambda t: np.cross(xyz[t[:, 1]] - xyz[t[:, 0]], xyz[t[:, 2]] - xyz[t[:, 0]]).sum(0)
        assert normal(contact["A"])[2] > 0 > normal(contact["B"])[2]
        # every split tetrahedron keeps its positive volume
        p = xyz[split["tetrahedra"]]
        assert np.all(np.linalg.det(p[:, 1:] - p[:, :1]) > 0)


def test_curved_faces_stay_on_their_surface_and_the_volume_bound_uses_the_deviation(mesher):
    solid = cylinder(h=1.0)
    mesh = cad_mesh.build(solid, DOC, dict(SETTINGS, h_mm=1.0))
    wall = mesh["faces"]["body3/extrude2/sketch1/side/rim"]
    r = np.hypot(*mesh["nodes_m"][np.unique(wall)][:, :2].T) * 1e3
    assert np.allclose(r, 5, rtol=0, atol=1e-12)
    exact = math.pi * 25 * 10
    assert mesh["volumes_mm3"]["body3"] < exact          # the inscribed prism
    # without its deviation the same mesh fails the volume check
    solid["plc"]["curved"][0]["deviation_mm"] = 0.0
    with pytest.raises(cad_mesh.Quality) as refused:
        cad_mesh.build(solid, DOC, dict(SETTINGS, h_mm=1.0))
    assert refused.value.params == {"reason": "volume", "body": "body3"}


def test_a_measure_the_mesh_does_not_match_is_refused(mesher):
    solid = stacked(side=False)
    solid["bodies"][1]["measure"]["volume"] = 109.0
    with pytest.raises(cad_mesh.Quality) as refused:
        cad_mesh.build(solid, DOC, SETTINGS)
    assert refused.value.params == {"reason": "volume", "body": "B"}


def test_body_sizes_and_mesh_size_faces_refine_where_they_apply(mesher):
    solid = stacked(side=False)
    coarse = cad_mesh.build(solid, DOC, dict(SETTINGS, h_mm=2.0))
    capped = cad_mesh.build(solid, dict(DOC, bodies=[dict(body="B", material="m", mesh_size=0.5)]), dict(SETTINGS, h_mm=2.0))
    count = lambda m, b: int(np.count_nonzero(m["regions"] == m["bodies"].index(b)))
    # B's cap refines B; A grades towards the finer contact facet it shares with B
    assert count(capped, "B") > 8 * count(coarse, "B")
    graded = cad_mesh.build(solid, dict(DOC, conditions=[dict(id="bc1", kind="mesh_size", size=0.3, faces=["A/box/left"],
                                                              unresolved=[])]), dict(SETTINGS, h_mm=2.0))
    # boundary triangles on the face keep within the size there (circumradius, meshloom's split rule)
    tri = graded["nodes_m"][graded["faces"]["A/box/left"]] * 1e3
    a, b, c = (np.linalg.norm(tri[:, i] - tri[:, j], axis=1) for i, j in ((1, 2), (0, 2), (0, 1)))
    area = 0.5 * np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)
    assert np.max(a * b * c / (4 * area)) <= 2 * 0.3


def test_tilted_planar_faces_mesh_in_the_workers_millimetres(mesher):
    """A body with six tilted faces whose corners are integers in mm: exactly coplanar as written.
    Scaled to metres first, the rounded corners are no longer coplanar and meshloom refuses the PLC;
    build hands meshloom the worker's millimetres and converts the nodes afterwards."""
    import meshloom
    solid = parallelepiped()
    points, facets = np.asarray(solid["plc"]["vertices_mm"], float), solid["plc"]["facets"]
    seed = np.asarray(solid["plc"]["regions"][0]["seed_mm"])
    with pytest.raises(ValueError, match="not in the facet's plane"):       # why the units matter
        meshloom.generate3d(points * 1e-3, facets, h=2e-3, region_points=[(seed * 1e-3, "A")])
    mesh = cad_mesh.build(solid, DOC, dict(SETTINGS, h_mm=2.0))
    assert mesh["volumes_mm3"]["A"] == pytest.approx(solid["bodies"][0]["measure"]["volume"], rel=1e-12)
    assert np.allclose(mesh["nodes_m"].max(axis=0) * 1e3, np.asarray(solid["bodies"][0]["measure"]["bbox"]["max"]), atol=1e-9)


def test_orientation_is_decided_exactly_near_zero():
    """Section 8, orientation: a volume the float determinant cannot sign is recomputed exactly from
    the mesher's millimetre doubles; only an exact volume <= 0 refuses."""
    nodes = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1],          # a unit tetrahedron
                      [0.25, 0.25, 0], [1e-300, 0, 1e-300], [0, 0, 1e-17]], float)
    cells = np.array([[0, 1, 2, 3],            # volume 1/6: never rechecked
                      [0, 1, 2, 4],            # flat, all four in z = 0: exactly 0
                      [0, 1, 2, 6],            # 1e-17 / 6: positive, below every float threshold here
                      [0, 2, 1, 6]])           # the same, inverted: exactly negative
    volumes = np.linalg.det(nodes[cells][:, 1:] - nodes[cells][:, :1]) / 6
    assert list(cad_mesh.nonpositive(nodes, cells, volumes)) == [False, True, False, True]
    # a float determinant that rounds a positive volume to zero or below does not refuse it
    wrong = volumes.copy()
    wrong[2] = -0.0
    assert not cad_mesh.nonpositive(nodes, cells, wrong)[2]
    assert cad_mesh.nonpositive(nodes, cells, np.array([np.nan] * 4))[1]


@pytest.mark.parametrize("kind,message,stage", [
    ("RecoveryError", "locked facets: moving S point 7", "recovery"),
    ("RoundingError", "rounding made two points equal", "rounding"),
    ("RefineError", "refinement: the cavity of facet point 9 is not star-shaped", "insertion"),
    ("InvalidPLC", "point 3 is not in the facet's plane", "plc"),
    ("NotClosed", "segment 1-2 lies on one facet", "plc"),
    ("RegionError", "a point outside every region", "regions"),
    ("MeshError", "internal", "internal"),
])
def test_a_mesher_failure_is_refused_by_stage(mesher, monkeypatch, kind, message, stage):
    """Section 8, reason mesher: a failure of meshloom on a valid PLC is CAD_MESH_QUALITY with the stage
    its exception names; meshloom's own words go to the log, not to the refusal."""
    import meshloom
    cls = getattr(meshloom, kind, None) or getattr(meshloom._core, kind)

    def fail(*a, **kw):
        if kind == "InvalidPLC":
            raise cls(message, 3)
        if kind == "NotClosed":
            raise cls(message, {"type": 6, "segment": (1, 2), "facets": (0,)})
        raise cls(message)
    monkeypatch.setattr(meshloom, "generate3d", fail)
    one, two = cylinder(h=1.0), stacked(side=False)
    with pytest.raises(cad_mesh.Quality) as refused:
        cad_mesh.build(one, DOC, SETTINGS)
    assert refused.value.params == {"reason": "mesher", "body": "body3", "stage": stage}
    assert message not in str(refused.value) and kind in refused.value.log and message in refused.value.log
    # with several bodies the failure is not tied to one: no body
    with pytest.raises(cad_mesh.Quality) as refused:
        cad_mesh.build(two, DOC, SETTINGS)
    assert refused.value.params == {"reason": "mesher", "stage": stage}
    # the subprocess's reply: CAD_MESH_QUALITY with those params and the mesher's words kept apart
    reply = cad_mesh._main(two, DOC, SETTINGS, "k" * 64)
    assert (reply["code"], reply["params"]) == ("CAD_MESH_QUALITY", {"reason": "mesher", "stage": stage})
    assert message not in reply["refused"] and message in reply["log"]


def test_a_mesh_takes_the_processors_it_may_use_up_to_four(mesher, monkeypatch):
    import meshloom
    asked, real = [], meshloom.generate3d
    monkeypatch.setattr(meshloom, "generate3d", lambda *a, **k: asked.append(k["threads"]) or real(*a, **k))
    built = []
    for usable in (1, 3, 64):
        monkeypatch.setattr(cad_mesh.os, "sched_getaffinity", lambda pid, n=usable: set(range(n)), raising=False)
        built.append(cad_mesh.build(cylinder(h=1.0), DOC, SETTINGS))
    assert asked == [1, 3, 4]
    for other in built[1:]:
        assert np.array_equal(built[0]["nodes_m"], other["nodes_m"]) and np.array_equal(built[0]["tetrahedra"], other["tetrahedra"])


def test_the_point_cap_stays_a_mesh_limit(mesher, monkeypatch):
    import meshloom

    def cap(*a, **kw):
        raise meshloom._core.RefineError("refinement inserted more than 1000 points (segment 3, facet 2)")
    monkeypatch.setattr(meshloom, "generate3d", cap)
    with pytest.raises(cad_mesh.TooLarge):
        cad_mesh.build(cylinder(h=1.0), DOC, SETTINGS)


def test_a_sliver_is_refused_with_its_ratio(mesher, monkeypatch):
    """Section 8, reason sliver: min over a body's tetrahedra of V / size(centroid)^3 below 1e-12. The
    stacked boxes mesh well above it; with the threshold raised past their smallest ratio, the first
    body whose minimum falls below it is named with that minimum."""
    solid = stacked(side=False)
    mesh = cad_mesh.build(solid, DOC, SETTINGS)
    p = mesh["nodes_m"][mesh["tetrahedra"]] * 1e3
    ratio = np.linalg.det(p[:, 1:] - p[:, :1]) / 6 / SETTINGS["h_mm"] ** 3
    lowest = {b: float(ratio[mesh["regions"] == i].min()) for i, b in enumerate(mesh["bodies"])}
    assert min(lowest.values()) > 1e-3 > cad_mesh.SLIVER_RATIO
    monkeypatch.setattr(cad_mesh, "SLIVER_RATIO", min(lowest.values()) * 1.000001)
    with pytest.raises(cad_mesh.Quality) as refused:
        cad_mesh.build(solid, DOC, SETTINGS)
    worst = min(lowest, key=lowest.get)
    assert refused.value.params["reason"] == "sliver" and refused.value.params["body"] == worst
    assert refused.value.params["min_ratio"] == pytest.approx(lowest[worst], rel=1e-9)


def test_a_closed_cavity_named_by_a_hole_point_stays_empty(mesher):
    """PLC v2 holes (section 8): a 20 mm cube with a closed 10 mm cavity meshes the solid only, 7,000 mm3
    (a filled cavity would give 8,000); the cavity's faces are boundary faces of the body, wound out of
    the solid into the cavity. Without the hole point the cavity is a region without a seed: the mesher
    refuses it as reason mesher, stage regions, as before the field existed."""
    mesh = cad_mesh.build(hollow_box(), DOC, dict(SETTINGS, h_mm=2.0))
    assert mesh["bodies"] == ["A"] and set(mesh["regions"].tolist()) == {0}
    assert mesh["volumes_mm3"]["A"] == pytest.approx(7000, rel=1e-12)
    xyz = mesh["nodes_m"] * 1e3
    for name, axis, sign in (("bottom", 2, 1), ("top", 2, -1), ("left", 0, 1), ("right", 0, -1)):
        tri = xyz[mesh["faces"][f"A/cavity/{name}"]]
        normal = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]).sum(axis=0)
        assert np.sign(normal[axis]) == sign and mesh["areas_mm2"][f"A/cavity/{name}"] == pytest.approx(100, rel=1e-12)
    with pytest.raises(cad_mesh.Quality) as refused:
        cad_mesh.build(hollow_box(holes=False), DOC, dict(SETTINGS, h_mm=2.0))
    assert refused.value.params == {"reason": "mesher", "body": "A", "stage": "regions"}
