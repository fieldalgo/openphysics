# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.contact3d``: frictionless small-strain contact of the bodies of a 3d component, or of a body and a rigid
plane or sphere.

The type connects a document to ``galerkin.contact3d.solve_frictionless_contact_3d``, whose physics its own tests
check. Checks registered before the implementation (2026-12-19):

- I1: the shipped example (a rigid sphere on a quarter block) through ``simcase.run`` against the engine called by
  this test on the same mesh with arguments it builds itself, the sphere's cap triangulated here by the registered
  rule (grid spacing element_size / 4 over the slave's rectangle grown by one element_size, cells within R sin 60
  degrees, two triangles per cell, lifted onto the sphere): SHA-256 of every array equal; also on the read-back.
- I2: the same body in mm and in m within 1e-10.
- C-A1: a block pressed by a rigid plane, uniform stress -E delta / L and pressure E delta / L, every node active
  (1e-9). C-A2: two bodies of different E in series across a gap g0, pushed by d > g0 (1e-9). C-A3: d < g0, no
  contact (multipliers exactly 0).
- L3: C-A1 against ``mechanics.plasticity3d`` with sigma_y high and the same prescribed displacement (1e-9).
- H1: at h = a/2, the contact radius from the area within 2h of Hertz's radius for the measured force.
- Refusals before the solve, the engine's refusals mapped, saved files and helpers.

Coulomb friction (``friction_coefficient``, ``load_factors``) routes to ``solve_frictional_contact_3d``. Checks
registered before its implementation (2026-12-19, F in the registration of the friction and model keys):

- F-I1: the example with friction 0.5 along [0.25, 0.5, 0.75, 1, 0.5] against the engine called by this test with the
  steps it builds itself: SHA-256 of every array of every step equal; also on the read-back. F-I2: mm and m, 1e-10.
- F-A1, F-A2: a block pressed and sheared on a rigid plane, its exact uniform stick (0.99 of the threshold) and slip
  (1.01, 30 degrees from x) states at both load factors, 1e-9.
- F-L1: friction 0 against the frictionless document, 1e-10. F-P1: a pair's coefficient overrides the entry's.
- F-R: the refusals by name; F-X: explain, fix and the saved files.
The ``friction_coefficient`` row of REFUSED was removed with the key's introduction (registered).
"""
import copy
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.contact3d  # noqa: E402
from galerkin import Mesh3D  # noqa: E402
from galerkin.contact3d import (ContactConvergenceError, ContactLoadStep3D, ContactPair3D, ElasticBody3D,  # noqa: E402
                                RigidSurface3D, solve_frictional_contact_3d, solve_frictionless_contact_3d)
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_contact3d, contact3d_supports,  # noqa: E402
                     mesh3d_from_arrays, mesh3d_to_arrays, run, solve_contact3d)

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "contact_sphere_on_block.json"
E, NU = 1.0e9, 0.3
R, A_TARGET = 0.050, 0.001
DELTA = 0.02e-3                                 # a^2 / R, written as the document writes it
ROLLERS = {"left": 0, "bottom": 1, "z0": 2}


def block(**physics):
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    entry = data["physics"]["indent"]
    for key, value in physics.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
    return data


def plane_block(delta_mm=0.004, point_z="4 mm"):
    return block(contact={"top": {"slave": "z1", "rigid_plane": {
        "point": ["0 mm", "0 mm", point_z], "normal": [0, 0, -1], "displacement": ["0 mm", "0 mm", f"{-delta_mm} mm"]}}})


def two_bodies(d_mm, gap_mm=0.5):
    return {"openphysics": "0.3", "name": "two bodies",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10 + gap_mm},
                "background": {"material": None},
                "features": [{"name": "lower", "type": "box", "xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0,
                              "zmax": 5, "material": "steel"},
                             {"name": "upper", "type": "box", "xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10,
                              "zmin": 5 + gap_mm, "zmax": 10 + gap_mm, "material": "brass"}]}}},
            "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3},
                          "brass": {"youngs_modulus": "100 GPa", "poisson_ratio": 0.34}},
            "physics": {"pair": {"type": "mechanics.contact3d",
                                 "supports": {"lower.x0": "roller", "lower.y0": "roller", "lower.z0": "roller",
                                              "upper.x0": "roller", "upper.y0": "roller"},
                                 "prescribed_displacement": {"upper.z1": {"z": f"{-d_mm} mm"}},
                                 "contact": {"face": {"slave": "upper.z0", "master": "lower.z1"}}}},
            "mesh": {"element_size": "2.5 mm"}}


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(np.asarray(a, dtype=float))
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def _engine_sha(r):
    parts = [np.asarray(x) for field in (r.displacement, r.strain, r.stress, r.applied_force, r.reaction_force,
                                         r.contact_force) for x in field]
    for c in r.contact:
        parts += [c.nodes, c.coordinates, c.contact_pressure, c.weighted_gap, c.gap, c.active, c.contact_force,
                  c.contact_area]
    return _sha(*parts, r.iterations, r.complementarity_residual)


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return err.value


def _rel(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), np.finfo(float).tiny))


@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.contact3d, "solve_frictionless_contact_3d", boom)
    monkeypatch.setattr(galerkin.contact3d, "solve_frictional_contact_3d", boom)


@pytest.fixture(scope="module")
def example():
    return run(Document.from_dict(block()), verbose=False)


# ----------------------------------------------------------------------------- I1, I2

def cap(slave_points, h, centre, radius):
    """The registered rule for a rigid sphere above a slave face normal to +z, written here: a grid of spacing at most
    h/4 over the slave's x-y rectangle grown by h, the cells whose corners lie within R sin 60 degrees of the axis,
    the triangles (00, 10, 11) of every cell then (00, 11, 01) of every cell, cells in row-major (x, then y) order,
    lifted to z = c_z - sqrt(R^2 - rho^2), each wound to face -z, the unused grid points dropped."""
    s = h / 4
    lo = slave_points[:, :2].min(axis=0) - h
    hi = slave_points[:, :2].max(axis=0) + h
    n = [max(int(math.ceil((hi[k] - lo[k]) / s)), 1) for k in range(2)]
    xs, ys = np.linspace(lo[0], hi[0], n[0] + 1), np.linspace(lo[1], hi[1], n[1] + 1)
    limit = (radius * math.sin(math.radians(60))) ** 2

    def ok(i, j):
        return (xs[i] - centre[0]) ** 2 + (ys[j] - centre[1]) ** 2 <= limit
    first, second = [], []
    idx = lambda i, j: i * (n[1] + 1) + j                       # noqa: E731
    for i in range(n[0]):
        for j in range(n[1]):
            if ok(i, j) and ok(i + 1, j) and ok(i + 1, j + 1) and ok(i, j + 1):
                first.append([idx(i, j), idx(i + 1, j), idx(i + 1, j + 1)])
                second.append([idx(i, j), idx(i + 1, j + 1), idx(i, j + 1)])
    tri = np.array(first + second)
    pts = np.array([[x, y, centre[2] - math.sqrt(max(radius ** 2 - ((x - centre[0]) ** 2 + (y - centre[1]) ** 2), 0.0))]
                    for x in xs for y in ys])
    for k, t in enumerate(tri):
        p = pts[t]
        if np.cross(p[1] - p[0], p[2] - p[0])[2] > 0:           # must face -z, toward the slave below
            tri[k] = t[[0, 2, 1]]
    used = np.unique(tri)
    renumber = {int(u): k for k, u in enumerate(used)}
    return pts[used], np.array([[renumber[int(v)] for v in t] for t in tri])


def test_i1_the_example_equals_the_direct_engine_call_bit_for_bit(example):
    data = block()
    mesh = build_thermal3d_mesh(data)
    faces = np.asarray(mesh.tagged_faces["z1"])
    held = {}
    for tag, c in ROLLERS.items():
        for n in np.unique(mesh.tagged_faces[tag]):
            held[(int(n), c)] = 0.0
    body_mesh = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=list(mesh.region_names),
                       tagged_faces={**{k: v for k, v in mesh.tagged_faces.items() if k != "z1"}, "slave": faces})
    body = ElasticBody3D(body_mesh, youngs_modulus={"polymer": E}, poisson_ratio={"polymer": NU},
                         prescribed_displacement=dict(sorted(held.items())), body_force_density=None, traction=None)
    nodes, tri = cap(np.asarray(mesh.nodes)[np.unique(faces)], 0.0005, (0.0, 0.0, 0.054), R)
    assert len(tri) == example.summary()["contact"]["ball"]["rigid_triangles"]
    sphere = RigidSurface3D(nodes, tri, prescribed_displacement=[0.0, 0.0, -DELTA])
    direct = solve_frictionless_contact_3d([body], [ContactPair3D((0, "slave"), sphere)])
    assert _engine_sha(example.engine) == _engine_sha(direct)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    again = solve_contact3d(Document.from_dict(data), back, verbose=False)
    assert _engine_sha(again.engine) == _engine_sha(direct)


def in_metres(data):
    comp = data["geometry"]["components"]["block"]
    comp["length_unit"] = "m"
    comp["domain"] = {k: v / 1000 for k, v in comp["domain"].items()}
    comp["features"][0]["layers"][0]["thickness"] /= 1000
    data["mesh"]["element_size"] = "0.0005 m"
    data["physics"]["indent"]["contact"]["ball"]["rigid_sphere"] = {
        "center": ["0 m", "0 m", "0.054 m"], "radius": "0.05 m", "displacement": ["0 m", "0 m", "-0.00002 m"]}
    return data


def test_i2_the_same_body_in_metres_gives_the_same_fields(example):
    metres = run(Document.from_dict(in_metres(block())), verbose=False)
    assert _rel(metres.displacement, example.displacement) <= 1e-10
    assert _rel(metres.stress, example.stress) <= 1e-10
    assert _rel(metres.contact_arrays()["contact_pressure"], example.contact_arrays()["contact_pressure"]) <= 1e-10


# ----------------------------------------------------------------------------- C-A1 to C-A3, L3

def test_ca1_a_rigid_plane_gives_the_uniform_patch_state():
    delta, height = 4e-6, 0.004
    result = run(Document.from_dict(plane_block()), verbose=False)
    sigma = -E * delta / height
    expected = np.zeros((3, 3))
    expected[2, 2] = sigma
    assert np.max(np.abs(np.asarray(result.stress) - expected)) <= 1e-9 * abs(sigma)
    c = result.contact_arrays()
    assert np.all(c["contact_active"] == 1)
    assert np.max(np.abs(c["contact_pressure"] + sigma)) <= 1e-9 * abs(sigma)
    assert abs(float(result.contact[0].contact_area) - 0.004 ** 2) <= 1e-9 * 0.004 ** 2


def test_ca2_two_bodies_in_series_across_a_gap_share_one_uniform_stress():
    d, g0, h = 0.6e-3, 0.5e-3, 5e-3
    result = run(Document.from_dict(two_bodies(0.6)), verbose=False)
    assert len(result.bodies) == 2
    sigma = -(d - g0) / (h / 200e9 + h / 100e9)
    expected = np.zeros((3, 3))
    expected[2, 2] = sigma
    assert np.max(np.abs(np.asarray(result.stress) - expected)) <= 1e-9 * abs(sigma)
    c = result.contact_arrays()
    assert np.all(c["contact_active"] == 1)
    assert np.max(np.abs(c["contact_pressure"] + sigma)) <= 1e-9 * abs(sigma)
    force = result.summary()["contact"]["face"]["contact_force"]["values"]
    assert abs(force[2] - (-sigma) * 1e-4) <= 1e-9 * abs(sigma) * 1e-4      # the slave (upper) body is pushed up


def test_ca2b_post_hoc_three_regions_on_two_bodies_keep_their_materials():
    """Post hoc (added after the fault injection of registration 2.8, item 6, passed C-A2): there the bodies and the
    regions come in the same order with one region each, so a material assigned by body index instead of region gives
    the same numbers. Here the lower body is two stacked steel boxes (three regions, two bodies): by body index the
    upper body would take steel. The closed form is C-A2's."""
    d, g0 = 0.6e-3, 0.5e-3
    data = two_bodies(0.6)
    features = data["geometry"]["components"]["c"]["features"]
    features[0]["zmax"] = 2.5
    features.insert(1, {**features[0], "name": "lower_top", "zmin": 2.5, "zmax": 5})
    data["physics"]["pair"]["contact"] = {"face": {"slave": "upper.z0", "master": "lower_top.z1"}}
    result = run(Document.from_dict(data), verbose=False)
    assert len(result.bodies) == 2 and len(result.mesh.region_names) == 3
    sigma = -(d - g0) / (5e-3 / 200e9 + 5e-3 / 100e9)
    assert np.max(np.abs(np.asarray(result.stress)[:, 2, 2] - sigma)) <= 1e-9 * abs(sigma)


def test_ca3_no_contact_when_the_push_does_not_close_the_gap():
    result = run(Document.from_dict(two_bodies(0.3)), verbose=False)
    c = result.contact_arrays()
    assert np.all(c["contact_pressure"] == 0) and np.all(c["contact_active"] == 0)
    upper = result.bodies[1][1] if result.summary()["bodies"][1] == ["brass"] else result.bodies[0][1]
    lower = np.setdiff1d(np.arange(result.mesh.num_nodes), upper)
    u = np.asarray(result.displacement)
    assert np.max(np.abs(u[upper] - [0, 0, -0.3e-3])) <= 1e-12 * 0.3e-3
    assert np.max(np.abs(u[lower])) == 0
    assert np.max(np.abs(np.asarray(result.stress))) <= 1e-9 * 100e9 * 0.3e-3 / 5e-3


def test_l3_the_plane_patch_equals_the_plasticity_document_with_the_same_displacement():
    contact = run(Document.from_dict(plane_block()), verbose=False)
    data = block(contact=None, prescribed_displacement={"z1": {"z": "-0.004 mm"}}, load_factors=[1])
    data["physics"]["indent"]["type"] = "mechanics.plasticity3d"
    data["materials"]["polymer"]["yield_stress"] = "1e6 GPa"
    plastic = run(Document.from_dict(data), verbose=False)
    assert _rel(contact.displacement, plastic.displacement) <= 1e-9
    assert _rel(contact.stress, plastic.stress) <= 1e-9


# ----------------------------------------------------------------------------- H1

def test_h1_the_contact_radius_is_within_2h_of_hertz_for_the_measured_force(example):
    estar = E / (1 - NU ** 2)
    force = 4 * abs(float(example.contact[0].contact_force[2]))           # a quarter block
    radius_h = (3 * force * R / (4 * estar)) ** (1 / 3)
    radius_m = math.sqrt(4 * float(example.contact[0].contact_area) / math.pi)
    assert abs(radius_m - radius_h) <= 2 * 0.0005


# ----------------------------------------------------------------------------- refusals

REFUSED = [
    ("element_order", 2, "E-CONTRACT", "linear tetrahedra"),
    ("load_factors", [1], "E-CONTRACT", "no load path"),
    ("load_steps", 2, "E-CONTRACT", "no load path"),
    ("yield_stress", "1 MPa", "E-CONTRACT", "mechanics.plasticity3d"),
    ("youngs_modulus", "1 GPa", "E-CONTRACT", "materials.<m>"),
    ("force", ["0 N", "0 N", "1 N"], "E-CONTRACT", "point loads"),
    ("stress_free_temperature", "293.15 K", "E-CONTRACT", "no heat"),
]


@pytest.mark.parametrize("key,value,code,words", REFUSED, ids=[r[0] for r in REFUSED])
def test_keys_the_type_does_not_take_are_refused_by_name(key, value, code, words, no_solve):
    err = _refusal(lambda: Document.from_dict(block(**{key: value})))
    path = f"physics.indent.{key}"
    assert (err.code, err.path) == (code, path)
    assert words in str(err) and str(err).count(path) == 1


def _ball(**changes):
    entry = copy.deepcopy(block()["physics"]["indent"]["contact"]["ball"])
    for key, value in changes.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
    return {"ball": entry}


VALIDATION = [
    ({"contact": None}, "E-KEY-MISSING", "physics.indent.contact"),
    ({"contact": _ball(rigid_sphere=None)}, "E-KEY-MISSING", "physics.indent.contact.ball"),
    ({"contact": _ball(master="z0")}, "E-CONTRACT", "physics.indent.contact.ball"),
    ({"contact": _ball(rigid_sphere=None, master="z1")}, "E-CONTRACT", "physics.indent.contact.ball.master"),
    ({"contact": _ball(slave="inside")}, "E-SELECTION-UNKNOWN", "physics.indent.contact.ball.slave"),
    ({"contact": _ball(rigid_sphere={"center": ["0 mm", "0 mm", "54 mm"], "radius": "0 mm"})}, "E-DOMAIN",
     "physics.indent.contact.ball.rigid_sphere.radius"),
    ({"contact": {"top": {"slave": "z1", "rigid_plane": {"point": ["0 mm", "0 mm", "4 mm"], "normal": [0, 0, 0]}}}},
     "E-DOMAIN", "physics.indent.contact.top.rigid_plane.normal"),
    ({"contact": {f"p{k}": _ball()["ball"] for k in range(17)}}, "E-DOMAIN", "physics.indent.contact"),
]


@pytest.mark.parametrize("physics,code,path", VALIDATION, ids=[str(i) for i in range(len(VALIDATION))])
def test_documents_out_of_contract_are_refused_before_the_solve(physics, code, path, no_solve):
    err = _refusal(lambda: Document.from_dict(block(**physics)).validate())
    assert (err.code, err.path) == (code, path)
    assert str(err).count(path) == 1


MESH_REFUSALS = [
    (lambda: plane_block(point_z="3.9 mm"), "E-DOMAIN", "physics.indent.contact.top.rigid_plane", "inside the slave"),
    (lambda: block(contact=_ball(rigid_sphere={"center": ["0 mm", "0 mm", "-54 mm"], "radius": "50 mm"})),
     "E-DOMAIN", "physics.indent.contact.ball.rigid_sphere.center", "behind the slave face"),
    (lambda: block(contact=_ball(rigid_sphere={"center": ["0 mm", "0 mm", "53.9 mm"], "radius": "50 mm"})),
     "E-DOMAIN", "physics.indent.contact.ball.rigid_sphere", "inside the slave"),
    (lambda: block(traction={"z1": ["0 MPa", "1 MPa", "0 MPa"]}), "E-CONTRACT", "physics.indent.contact.ball.slave",
     "carries no other load"),
    (lambda: block(supports={"left": "roller", "bottom": "roller"}), "E-CONTRACT", "physics.indent.supports",
     "free to move"),
]


@pytest.mark.parametrize("make,code,path,words", MESH_REFUSALS, ids=[str(i) for i in range(len(MESH_REFUSALS))])
def test_documents_refused_on_the_mesh_before_the_solve(make, code, path, words, no_solve):
    err = _refusal(lambda: run(Document.from_dict(make()), verbose=False))
    assert (err.code, err.path) == (code, path)
    assert words in str(err)


def test_contact_surfaces_must_lie_on_one_other_body(no_solve):
    data = two_bodies(0.6)
    data["physics"]["pair"]["contact"] = {"face": {"slave": "x0", "master": "lower.z1"}}
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.pair.contact.face.slave") and "2 separate bodies" in str(err)
    data["physics"]["pair"]["contact"] = {"face": {"slave": "upper.z0", "master": "upper.x1"}}
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.pair.contact.face.master") and "self contact" in str(err)
    data["physics"]["pair"]["contact"] = {"face": {"slave": "upper", "rigid_sphere": {
        "center": ["5 mm", "5 mm", "-60 mm"], "radius": "50 mm"}}}
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.pair.contact.face.slave") and "one plane face" in str(err)


def test_a_mesh_over_the_size_bound_is_refused(monkeypatch, no_solve):
    import simcase.mechanics_nonlinear3d as nl
    monkeypatch.setattr(nl, "MAXIMUM_CONTACT_UNKNOWNS", 300)
    err = _refusal(lambda: run(Document.from_dict(block()), verbose=False))
    assert (err.code, err.path) == ("E-MESH-COUNT", "mesh.element_size")


def test_the_engine_refusals_are_mapped(monkeypatch):
    def settle(*args, **kwargs):
        raise ContactConvergenceError("active set cycles (revisits an earlier set)", ())
    monkeypatch.setattr(galerkin.contact3d, "solve_frictionless_contact_3d", settle)
    err = _refusal(lambda: run(Document.from_dict(block()), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", "physics.indent.contact") and "does not settle" in str(err)

    def overlap(*args, **kwargs):
        raise ValueError("master projections overlap on a slave face")
    monkeypatch.setattr(galerkin.contact3d, "solve_frictionless_contact_3d", overlap)
    err = _refusal(lambda: run(Document.from_dict(block()), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.indent.contact") and "overlap" in str(err)


def _off_the_nodes(size, friction=None, factors=(1.0,)):
    """The example's sphere 5 um into a full 8 x 8 x 4 mm block, off a node; Hertz gives 3.66 N."""
    d = block()
    d["geometry"]["components"]["block"]["domain"].update(xmax=8, ymax=8)
    d["mesh"]["element_size"] = size
    entry = d["physics"]["indent"]
    entry["supports"] = {"z0": "fixed"}
    entry["contact"]["ball"]["rigid_sphere"].update(center=["4.3 mm", "4.2 mm", "54 mm"],
                                                    displacement=["0 mm", "0 mm", "-0.005 mm"])
    if friction is not None:
        entry.update(friction_coefficient=friction, load_factors={"values": list(factors)})
    return Document.from_dict(d)


@pytest.mark.parametrize("friction", [None, .3])
def test_a_contact_the_mesh_misses_is_refused_at_its_pair(friction):
    err = _refusal(lambda: run(_off_the_nodes("2 mm", friction), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", "physics.indent.contact.ball")
    assert "contact force is 0 N" in str(err) 
    # the deepest point is the lowest node of the faceted sphere, which lies above the apex of the exact one
    top = np.array([[0.0, 0.0, 4e-3], [8e-3, 8e-3, 4e-3]])
    overlap = 5e-6 - (cap(top, 2e-3, (4.3e-3, 4.2e-3, 54e-3), R)[0][:, 2].min() - 4e-3)
    assert f"overlap by {overlap:.3g} m" in str(err) and 3e-6 < overlap <= 5e-6


def test_a_load_factor_without_contact_gives_the_warning():
    r = run(_off_the_nodes("1 mm", .3, (.2, 1.)), verbose=False)
    found = [d for d in r.doc.diagnostics if d.code == "W-CONTACT-MISSED"]
    assert {d.path for d in found} == {"physics.indent.contact.ball"} and "step 0" in found[0].message
    assert "W-CONTACT-MISSED" in [d["code"] for d in r.summary()["diagnostics"]]

    data = copy.deepcopy(_off_the_nodes("1 mm", .3, (.2, 1.)).data)                      # and --strict counts it unless it is accepted
    data["physics"]["indent"]["accept"] = {"W-CONTACT-MISSED": "only the last step is read"}
    assert all(d.acknowledged for d in run(Document.from_dict(data), verbose=False).doc.diagnostics if d.code == "W-CONTACT-MISSED")
    from simcase.cli import LATE_WARNINGS
    assert {"W-CONTACT-MISSED", "W-CONTACT-COARSE"} <= LATE_WARNINGS

    from simcase.diagnostics import DiagnosticList
    again = r.doc                                             # run once more with a contact that every step finds
    again.data["physics"]["indent"]["contact"]["ball"]["rigid_sphere"]["displacement"][2] = "-0.02 mm"
    again.data["mesh"]["element_size"] = "0.5 mm"
    again.data["physics"]["indent"]["load_factors"] = {"values": [1.0]}
    second = run(again, verbose=False)
    assert isinstance(second.doc.diagnostics, DiagnosticList)
    # nothing of the first run is left; the second patch has 2.8 elements to its edge, and says so
    assert [d.code for d in second.doc.diagnostics if d.code.startswith("W-CONTACT")] == ["W-CONTACT-COARSE"]


# ----------------------------------------------------------------------------- saved files, helpers

def test_the_saved_files(example, tmp_path):
    out = example.save(tmp_path / "out")
    summary = json.loads((Path(out) / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "mechanics.contact3d-result-v1"
    assert summary["field_layout"] == "contact3d-p1-node-tet-regions-v1"
    assert summary["field_units"]["contact_pressure"] == "Pa" and summary["field_units"]["gap"] == "m"
    assert summary["contact"]["ball"]["master"] == "rigid_sphere"
    assert summary["contact"]["ball"]["active_nodes"] >= 1
    with np.load(Path(out) / "fields.npz") as z:
        m = len(example.contact[0].nodes)
        assert z["contact_pressure"].shape == (m,) and z["contact_node_ids"].shape == (m,)
        assert z["displacement"].shape == (example.mesh.num_nodes, 3)
        assert np.array_equal(z["displacement"], example.displacement)


def test_the_helpers_answer_as_run_and_refuse_other_types():
    data = block()
    mesh = build_thermal3d_mesh(data)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert contact3d_supports(data, back) == {"left": ("x",), "bottom": ("y",), "z0": ("z",)}
    assert check_contact3d(data, back) is None
    other = copy.deepcopy(data)
    other["physics"]["indent"] = {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"}}
    for fn in (contact3d_supports, check_contact3d):
        err = _refusal(lambda fn=fn: fn(other, back))
        assert err.code == "E-CONTRACT" and "mechanics.contact3d document" in str(err)


# ----------------------------------------------------------------------------- Coulomb friction (F in the registration)

PATH = [0.25, 0.5, 0.75, 1.0, 0.5]


def _friction_sha(r):
    parts = []
    for step in r.steps:
        parts += [np.asarray(x) for field in (step.displacement, step.strain, step.stress, step.applied_force,
                                              step.reaction_force, step.contact_force) for x in field]
        for c in step.contact:
            parts += [c.nodes, c.coordinates, c.normal, c.contact_pressure, c.tangential_traction, c.weighted_gap, c.gap,
                      c.weighted_slip_increment, c.slip_increment, c.slip, c.state, c.contact_force, c.contact_area,
                      c.stick_area]
        parts += [step.iterations, step.complementarity_residual]
    return _sha(*parts, r.friction_coefficient)


@pytest.fixture(scope="module")
def friction_example():
    return run(Document.from_dict(block(friction_coefficient=0.5, load_factors={"values": PATH})), verbose=False)


def test_fi1_the_frictional_example_equals_the_direct_engine_call_bit_for_bit(friction_example):
    data = block(friction_coefficient=0.5, load_factors={"values": PATH})
    mesh = build_thermal3d_mesh(data)
    faces = np.asarray(mesh.tagged_faces["z1"])
    held = {}
    for tag, c in ROLLERS.items():
        for n in np.unique(mesh.tagged_faces[tag]):
            held[(int(n), c)] = 0.0
    body_mesh = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=list(mesh.region_names),
                       tagged_faces={**{k: v for k, v in mesh.tagged_faces.items() if k != "z1"}, "slave": faces})
    nodes, tri = cap(np.asarray(mesh.nodes)[np.unique(faces)], 0.0005, (0.0, 0.0, 0.054), R)
    steps = []
    for s in PATH:
        body = ElasticBody3D(body_mesh, youngs_modulus={"polymer": E}, poisson_ratio={"polymer": NU},
                             prescribed_displacement={k: s * v for k, v in sorted(held.items())},
                             body_force_density=None, traction=None)
        sphere = RigidSurface3D(nodes, tri, prescribed_displacement=[s * 0.0, s * 0.0, s * -DELTA])
        steps.append(ContactLoadStep3D([body], [ContactPair3D((0, "slave"), sphere)]))
    direct = solve_frictional_contact_3d(steps, friction_coefficient=[0.5])
    assert _friction_sha(friction_example.engine) == _friction_sha(direct)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    again = solve_contact3d(Document.from_dict(data), back, verbose=False)
    assert _friction_sha(again.engine) == _friction_sha(direct)


def test_fi2_the_frictional_body_in_metres_gives_the_same_fields(friction_example):
    data = in_metres(block(friction_coefficient=0.5, load_factors={"values": PATH}))
    metres = run(Document.from_dict(data), verbose=False)
    a, b = metres.contact_arrays(), friction_example.contact_arrays()
    assert _rel(metres.arrays()["displacement"], friction_example.arrays()["displacement"]) <= 1e-10
    for key in ("contact_pressure", "tangential_traction", "slip"):
        assert _rel(a[key], b[key]) <= 1e-10, key


#: the block of F-A1 and F-A2: 6 mm x 5 mm x 3 mm on a rigid plane at z = 0, mu 0.3, D_n 0.003 mm
FA_E, FA_NU, FA_MU, FA_H, FA_DN = 1.0e9, 0.3, 0.3, 3e-3, 3e-6
FA_G = FA_E / (2 * (1 + FA_NU))
FA_LAM = FA_E * FA_NU / ((1 + FA_NU) * (1 - 2 * FA_NU))
FA_THRESHOLD = FA_MU * (FA_LAM + 2 * FA_G) * FA_DN / FA_G          # D_t*: 1.05 D_n


def sheared_block(ratio, angle_deg, mu=FA_MU, pair_mu=None, factors=(0.5, 1.0)):
    """The F-A document at |D_t| = ratio D_t* along angle_deg from x, with the exact side tractions of the uniform
    state at load factor 1 (stick below the threshold, slip above it)."""
    d = np.array([math.cos(math.radians(angle_deg)), math.sin(math.radians(angle_deg))])
    dt = ratio * FA_THRESHOLD
    eps = -FA_DN / FA_H
    shear = FA_G * min(dt, FA_THRESHOLD) / FA_H                      # sigma_tz at load factor 1
    sxx, sxz, syz = float(FA_LAM * eps), float(shear * d[0]), float(shear * d[1])
    ux, uy = float(dt * d[0]), float(dt * d[1])

    def pa(v):
        return f"{v!r} Pa"
    entry = {"type": "mechanics.contact3d",
             "prescribed_displacement": {"z1": {"x": f"{ux!r} m", "y": f"{uy!r} m",
                                                "z": f"{-FA_DN!r} m"}},
             "traction": {"left": [pa(-sxx), pa(0.0), pa(-sxz)], "right": [pa(sxx), pa(0.0), pa(sxz)],
                          "bottom": [pa(0.0), pa(-sxx), pa(-syz)], "top": [pa(0.0), pa(sxx), pa(syz)]},
             "contact": {"base": {"slave": "z0", "rigid_plane": {"point": ["0 mm", "0 mm", "0 mm"],
                                                                 "normal": [0, 0, 1]}}},
             "load_factors": {"values": list(factors)}}
    if mu is not None:
        entry["friction_coefficient"] = mu
    if pair_mu is not None:
        entry["contact"]["base"]["friction_coefficient"] = pair_mu
    return {"openphysics": "0.3", "name": "sheared block",
            "geometry": {"version": 1, "components": {"block": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 6, "ymin": 0, "ymax": 5, "zmin": 0, "zmax": 3},
                "background": {"material": None},
                "features": [{"name": "block", "type": "layers", "z0": 0,
                              "layers": [{"name": "body", "thickness": 3, "material": "m"}]}]}}},
            "materials": {"m": {"youngs_modulus": "1 GPa", "poisson_ratio": 0.3}},
            "physics": {"shear": entry}, "mesh": {"element_size": "1 mm"}}, d, dt


def check_uniform_step(result, k, s, d, dt, slipping):
    """Step k (load factor s) of an F-A run against the exact uniform state."""
    step = result.engine.steps[k]
    c = step.contact[0]
    slip_total = s * (dt - FA_THRESHOLD) * d if slipping else np.zeros(2)
    x = np.asarray(result.mesh.nodes)
    z = x[:, 2] / FA_H
    u = np.zeros_like(x)
    u[:, :2] = slip_total + np.outer(z, s * dt * d - slip_total)
    u[:, 2] = -s * FA_DN * z
    got = np.asarray(result.history[k].displacement)
    assert np.max(np.abs(got - u)) <= 1e-9 * np.max(np.abs(u))
    eps = -s * FA_DN / FA_H
    tau = FA_G * (s * dt - np.linalg.norm(slip_total)) / FA_H
    sigma = np.diag([FA_LAM * eps, FA_LAM * eps, (FA_LAM + 2 * FA_G) * eps])
    sigma[0, 2] = sigma[2, 0] = tau * d[0]
    sigma[1, 2] = sigma[2, 1] = tau * d[1]
    stress = np.asarray(result.history[k].stress)
    assert np.max(np.abs(stress - sigma)) <= 1e-9 * np.max(np.abs(sigma))
    pressure = -(FA_LAM + 2 * FA_G) * eps
    assert np.all(np.asarray(c.state) == (2 if slipping else 1))
    assert np.max(np.abs(np.asarray(c.contact_pressure) - pressure)) <= 1e-9 * pressure
    traction = np.zeros(3)
    traction[:2] = -tau * d                                            # on the slave: sigma . (-e_z)
    assert np.max(np.abs(np.asarray(c.tangential_traction) - traction)) <= 1e-9 * pressure
    if slipping:
        assert np.max(np.abs(np.linalg.norm(np.asarray(c.tangential_traction), axis=1) - FA_MU * pressure)) \
            <= 1e-9 * pressure
    slip = np.zeros(3)
    slip[:2] = slip_total
    scale = np.linalg.norm(slip_total) if slipping else dt
    assert np.max(np.abs(np.asarray(c.slip) - slip)) <= 1e-9 * scale


@pytest.mark.parametrize("ratio,angle,slipping", [(0.99, 0.0, False), (1.01, 30.0, True)], ids=["fa1-stick", "fa2-slip"])
def test_fa_the_sheared_block_takes_the_exact_uniform_states(ratio, angle, slipping):
    data, d, dt = sheared_block(ratio, angle)
    result = run(Document.from_dict(data), verbose=False)
    for k, s in enumerate((0.5, 1.0)):
        check_uniform_step(result, k, s, d, dt, slipping)
    c = result.contact_arrays()
    assert np.all(c["contact_state"] == (2 if slipping else 1)) and np.all(c["contact_active"] == 1)
    # post hoc (after error injection E4 passed): the saved arrays are those of the last load factor, against the
    # closed form there, not against the result's own contact property
    slip = np.zeros(3)
    slip[:2] = (dt - FA_THRESHOLD) * d if slipping else 0.0
    assert np.max(np.abs(c["slip"] - slip)) <= 1e-9 * (np.linalg.norm(slip) if slipping else dt)
    pressure = (FA_LAM + 2 * FA_G) * FA_DN / FA_H
    assert np.max(np.abs(c["contact_pressure"] - pressure)) <= 1e-9 * pressure
    assert result.arrays()["displacement"].shape == (2, result.mesh.num_nodes, 3)


def test_fl1_friction_zero_gives_the_frictionless_solution(example):
    zero = run(Document.from_dict(block(friction_coefficient=0)), verbose=False)
    a, b = zero.contact_arrays(), example.contact_arrays()
    assert _rel(zero.solid.displacement, example.displacement) <= 1e-10
    assert _rel(a["contact_pressure"], b["contact_pressure"]) <= 1e-10
    assert np.array_equal(a["contact_active"], b["contact_active"])


def test_fp1_a_pair_coefficient_overrides_the_entry(tmp_path):
    over = run(Document.from_dict(sheared_block(1.01, 30.0, mu=0.1, pair_mu=0.3)[0]), verbose=False)
    plain = run(Document.from_dict(sheared_block(1.01, 30.0)[0]), verbose=False)
    a, b = over.arrays(), plain.arrays()
    assert a.keys() == b.keys() and all(_sha(a[k]) == _sha(b[k]) for k in a)
    assert over.summary()["contact"]["base"]["friction_coefficient"]["value"] == 0.3


FRICTION_REFUSALS = [
    (dict(load_factors={"values": [0.5, 1]}), "E-CONTRACT", "physics.indent.load_factors", "no load path"),
    (dict(friction_coefficient=0.3, load_steps=2), "E-CONTRACT", "physics.indent.load_steps", "give load_factors"),
    (dict(friction_coefficient=-0.1), "E-DOMAIN", "physics.indent.friction_coefficient", ">= 0"),
    (dict(contact=_ball(friction_coefficient=-0.1)), "E-DOMAIN", "physics.indent.contact.ball.friction_coefficient",
     ">= 0"),
    (dict(friction_coefficient=0.3, load_factors={"values": []}), "E-DOMAIN", "physics.indent.load_factors",
     "1 to 200"),
    (dict(friction_coefficient=0.3, load_factors={"values": [1] * 201}), "E-DOMAIN", "physics.indent.load_factors",
     "1 to 200"),
]


@pytest.mark.parametrize("physics,code,path,words", FRICTION_REFUSALS,
                         ids=[str(i) for i in range(len(FRICTION_REFUSALS))])
def test_fr_friction_refusals_by_name(physics, code, path, words, no_solve):
    err = _refusal(lambda: run(Document.from_dict(block(**physics)), verbose=False))
    assert (err.code, err.path) == (code, path)
    assert words in str(err) and str(err).count(path) == 1


def test_fr_a_nonfinite_load_factor_is_refused(no_solve):
    data = block(friction_coefficient=0.3, load_factors={"values": [0.5, 1]})
    doc = Document.from_dict(data)
    doc.si["physics"]["indent"]["load_factors"] = [0.5, float("nan")]
    err = _refusal(doc.validate)
    assert (err.code, err.path) == ("E-DOMAIN", "physics.indent.load_factors") and "finite" in str(err)


def test_fr_the_frictional_engine_refusals_are_mapped(monkeypatch):
    def settle(*args, **kwargs):
        raise ContactConvergenceError("step 1: the frictional Newton iteration did not settle within 50 iterations",
                                      ())
    monkeypatch.setattr(galerkin.contact3d, "solve_frictional_contact_3d", settle)
    data = block(friction_coefficient=0.3, load_factors={"values": [0.5, 0.75]})
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", "physics.indent.contact")
    assert "does not settle at load factor 0.75" in str(err)

    def other(*args, **kwargs):
        raise ValueError("step 1: contact pairs must have the structure of step 0")
    monkeypatch.setattr(galerkin.contact3d, "solve_frictional_contact_3d", other)
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.indent.contact") and "structure of step 0" in str(err)


def test_fx_validate_explain_fix_and_the_saved_files(friction_example, tmp_path, capsys):
    from simcase.cli import main
    data = sheared_block(0.99, 0.0)[0]
    data["physics"]["shear"]["friction_coefficient"] = "0.3"
    data["physics"]["shear"]["contact"]["base"]["friction_coefficient"] = 0.3
    path = tmp_path / "shear.json"
    path.write_text(json.dumps(data, indent=1), encoding="utf-8")
    assert main(["fix", "--in-place", str(path)]) == 0
    fixed = json.loads(path.read_text(encoding="utf-8"))
    assert fixed["physics"]["shear"]["friction_coefficient"] == 0.3
    assert main(["validate", str(path)]) == 0
    capsys.readouterr()
    assert main(["explain", "--json", str(path)]) == 0
    rows = {r["path"]: r for r in json.loads(capsys.readouterr().out)}
    for key in ("physics.shear.friction_coefficient", "physics.shear.contact.base.friction_coefficient"):
        assert (rows[key]["value"], rows[key]["unit"]) == (0.3, "1"), key
    assert rows["physics.shear.load_factors"]["value"] == [0.5, 1.0]
    written = sheared_block(0.99, 0.0, pair_mu=0.3)[0]
    a = run(Document.from_dict(fixed), verbose=False).arrays()
    b = run(Document.from_dict(written), verbose=False).arrays()
    assert a.keys() == b.keys() and all(_sha(a[k]) == _sha(b[k]) for k in a)
    out = Path(friction_example.save(tmp_path / "out"))
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "mechanics.contact3d-friction-result-v1"
    assert summary["field_layout"] == "contact3d-friction-p1-node-tet-regions-v1"
    assert summary["load_factors"] == PATH and len(summary["steps"]) == len(PATH)
    assert summary["contact"]["ball"]["friction_coefficient"]["value"] == 0.5
    m = len(friction_example.contact[0].nodes)
    with np.load(out / "fields.npz") as z:
        assert z["displacement"].shape == (len(PATH), friction_example.mesh.num_nodes, 3)
        assert z["reaction_force"].shape == (len(PATH), friction_example.mesh.num_nodes, 3)
        assert z["load_factor"].shape == (len(PATH),)
        for key in ("tangential_traction", "slip", "contact_normal"):
            assert z[key].shape == (m, 3), key
        assert z["contact_state"].shape == (m,)
