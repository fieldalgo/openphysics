# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.contact3d`` with ``sliding: "large"``: the document routed to galerkin's large-sliding solvers.

Checks registered before the implementation (2026-12-24, with its first amendment):

- K2: for both large routes, a document and the direct engine call built by this test (its mesh, bodies and the
  registered extended plane) give the same arrays to the bit (frictionless: a block pressed along factors 0.25 to 1
  while the plane is translated by three widths; frictional: the same with mu 0.3); the small routes are the existing
  I1 and F-I1.
- K3: rows of factor 1 whose plane motion slides the sheared block of F-A2 in full slip in every row, the side faces
  carrying the tractions of the uniform state: displacement, stress, pressure, tangential traction, slip increment and
  slip equal the closed form to 1e-9 in every row, and |Q/N - mu| <= 1e-9.
- K4: a load_path of three rows gives three steps, load_factors of n gives n; a translation table of another length is
  refused by name.
- K5: a clamped strip pressed by a rigid sphere by one thickness gives W-CONTACT-ROTATION; a sphere that no row finds
  is refused (E-DOMAIN) at its pair; a sphere that one row finds and the next misses gives W-CONTACT-MISSED at its
  pair; --strict ends with 3 on each warning and with 0 when it is accepted with a reason.
- K6: refusals by name (translation on a body master, a frictionless small-sliding load path, an unknown column, a
  translation beside the surface's own displacement, a plane facing away from the slave).
- K9: a block slid by three widths over a rigid plane gives the same normal force in every row to 1e-9; a sphere
  dragged across a block equals the engine called with a cap built here over the whole path, and no paired node lies
  within one grid spacing of the edge of the kind's cap.
- K10: each injected fault (the translation scaled by the load factor, rows shifted by one, the plane not extended,
  the pair names of two pairs' warnings swapped) fails at least one of these tests.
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
from galerkin.contact3d import (ContactLoadStep3D, ContactPair3D, ElasticBody3D, RigidSurface3D,  # noqa: E402
                                solve_large_sliding_contact_3d, solve_large_sliding_frictional_contact_3d)
from simcase import Document, DocumentError, build_thermal3d_mesh, run  # noqa: E402
from simcase.cli import main  # noqa: E402

E, NU, MU = 1.0e9, 0.3, 0.3
W, H, DN = 6e-3, 3e-3, 3e-6                       # the block's length along x, its height, the press
G = E / (2 * (1 + NU))
LAM = E * NU / ((1 + NU) * (1 - 2 * NU))
THRESHOLD = MU * (LAM + 2 * G) * DN / G           # the tangential motion of the top at which the base slips
REASON = "the run is read for its trend only"


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(np.asarray(a, dtype=float))
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def _engine_sha(r):
    parts = []
    for step in r.steps:
        parts += [np.asarray(x) for field in (step.displacement, step.strain, step.stress, step.applied_force,
                                              step.reaction_force, step.contact_force) for x in field]
        for c in step.contact:
            for name in ("nodes", "coordinates", "normal", "contact_pressure", "tangential_traction", "weighted_gap",
                         "gap", "active", "slip_increment", "slip", "state", "contact_force", "contact_area"):
                if hasattr(c, name):
                    parts.append(getattr(c, name))
        parts += [step.iterations, step.complementarity_residual]
    return _sha(*parts)


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return err.value


def _mm(v):
    return f"{v * 1e3!r} mm"


def block_document(entry, length=W, width=5e-3, height=H, size="1 mm"):
    return {"openphysics": "0.3", "name": "slid block",
            "geometry": {"version": 1, "components": {"block": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": length * 1e3, "ymin": 0, "ymax": width * 1e3, "zmin": 0,
                           "zmax": height * 1e3},
                "background": {"material": None},
                "features": [{"name": "block", "type": "layers", "z0": 0,
                              "layers": [{"name": "body", "thickness": height * 1e3, "material": "m"}]}]}}},
            "materials": {"m": {"youngs_modulus": "1 GPa", "poisson_ratio": NU}},
            "physics": {"slide": {"type": "mechanics.contact3d", "sliding": "large", **entry}},
            "mesh": {"element_size": size}}


def plane_entry(rows, factors=None, top=(0.0, 0.0, -DN), mu=None):
    """The block held at its top face, pressed on the plane z = 0 that the rows translate."""
    entry = {"prescribed_displacement": {"z1": {"x": _mm(top[0]), "y": _mm(top[1]), "z": _mm(top[2])}},
             "contact": {"base": {"slave": "z0", "rigid_plane": {"point": ["0 mm", "0 mm", "0 mm"],
                                                                 "normal": [0, 0, 1]}}},
             "load_path": {"translation": {"base": [[_mm(v) for v in row] for row in rows]}}}
    if factors is not None:
        entry["load_path"]["load_factor"] = {"values": list(factors)}
    if mu is not None:
        entry["friction_coefficient"] = mu
    return entry


def reach(points, rows, moves, margin):
    """The registered reach of a slave over a path, written here: the slave nodes, each row's nodes moved by the factor
    times each extreme of the body's prescribed displacements and back by the row's translation, all grown by margin
    along +-x, +-y and +-z."""
    cloud = [points] + [points + s * d - t for s, t in rows for d in moves]
    cloud = np.concatenate(cloud)
    return np.concatenate([cloud] + [cloud + sign * margin * e for e in np.eye(3) for sign in (-1.0, 1.0)])


def square(points, p0, n):
    """The registered rigid plane over ``points``: a square centred at their centroid's projection, half side twice
    their largest distance from the centroid, wound along n."""
    n = np.asarray(n, float) / np.linalg.norm(n)
    c = points.mean(axis=0)
    c = c - np.dot(c - p0, n) * n
    h = 2.0 * float(np.max(np.linalg.norm(points - points.mean(axis=0), axis=1)))
    a = np.zeros(3)
    a[int(np.argmin(np.abs(n)))] = 1.0
    e1 = np.cross(n, a)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    nodes = np.array([c - h * e1 - h * e2, c + h * e1 - h * e2, c + h * e1 + h * e2, c - h * e1 + h * e2])
    return nodes, np.array([[0, 1, 2], [0, 2, 3]])


def direct_plane(data, factors, mu=None):
    """The engine called on the document's mesh with bodies, steps and the extended plane built here (the top's
    displacement and the rows' translations as the document gives them in SI)."""
    si = Document.from_dict(copy.deepcopy(data)).si["physics"]["slide"]
    top = [float(si["prescribed_displacement"]["z1"][c]) for c in "xyz"]
    rows = [[float(v) for v in row] for row in si["load_path"]["translation"]["base"]]
    mesh = build_thermal3d_mesh(data)
    slave = np.asarray(mesh.tagged_faces["z0"])
    held = {(int(n), c): float(top[c]) for n in np.unique(mesh.tagged_faces["z1"]) for c in range(3)}
    body_mesh = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=list(mesh.region_names),
                       tagged_faces={**{k: v for k, v in mesh.tagged_faces.items() if k != "z0"}, "slave": slave})
    points = np.asarray(mesh.nodes)[np.unique(slave)]
    values = np.array([[held.get((n, c), 0.0) for c in range(3)] for n, _c in held])
    moves = np.array([values.min(axis=0), values.max(axis=0)])
    cloud = reach(points, [(s, np.asarray(t)) for s, t in zip(factors, rows)], moves, 2.0e-3)
    nodes, tri = square(cloud, np.zeros(3), (0, 0, 1))
    steps = []
    for s, t in zip(factors, rows):
        body = ElasticBody3D(body_mesh, youngs_modulus={"m": E}, poisson_ratio={"m": NU},
                             prescribed_displacement={k: s * v for k, v in sorted(held.items())},
                             body_force_density=None, traction=None)
        steps.append(ContactLoadStep3D([body], [ContactPair3D((0, "slave"), RigidSurface3D(
            nodes, tri, prescribed_displacement=[float(v) for v in t]))]))
    if mu is None:
        return solve_large_sliding_contact_3d(steps)
    return solve_large_sliding_frictional_contact_3d(steps, friction_coefficient=[mu])


# ----------------------------------------------------------------------------- K2
K2_FACTORS = (0.25, 0.5, 0.75, 1.0)
K2_ROWS = [(-k * W, 0.0, 0.0) for k in range(4)]


@pytest.mark.parametrize("mu", [None, MU], ids=["frictionless", "frictional"])
def test_k2_a_large_sliding_document_equals_the_direct_engine_call_bit_for_bit(mu):
    top = (0.3 * THRESHOLD, 0.0, -DN)
    data = block_document(plane_entry(K2_ROWS, K2_FACTORS, top, mu))
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    direct = direct_plane(data, K2_FACTORS, mu)
    assert _engine_sha(result.engine) == _engine_sha(direct)
    assert result.summary()["result_format"] == ("mechanics.contact3d-path-result-v1" if mu is None
                                                 else "mechanics.contact3d-path-friction-result-v1")
    arrays = result.arrays()
    for k, step in enumerate(direct.steps):
        assert np.array_equal(arrays["displacement"][k], step.displacement[0])
        assert np.array_equal(arrays["stress"][k], step.stress[0])
        assert np.max(np.abs(arrays["translation"][k, 0] - K2_ROWS[k])) <= 1e-15


# ----------------------------------------------------------------------------- K3
def test_k3_rows_of_full_slip_take_the_exact_uniform_state():
    d = np.array([1.0, 0.0])
    dt = 1.2 * THRESHOLD                                             # the top's tangential motion: the base slips
    eps = -DN / H
    pressure = -(LAM + 2 * G) * eps
    tau = MU * pressure
    sxx, sxz = float(LAM * eps), float(tau * d[0])

    def pa(v):
        return f"{v!r} Pa"
    shifts = [0.0, 1e-3, 2.5e-3, 4e-3]                               # the plane moves along -x: the block slips along +x
    entry = plane_entry([(-c, 0.0, 0.0) for c in shifts], [1.0] * len(shifts), (dt, 0.0, -DN), MU)
    entry["traction"] = {"left": [pa(-sxx), pa(0.0), pa(-sxz)], "right": [pa(sxx), pa(0.0), pa(sxz)],
                         "bottom": [pa(0.0), pa(-sxx), pa(0.0)], "top": [pa(0.0), pa(sxx), pa(0.0)]}
    result = run(Document.from_dict(block_document(entry)), verbose=False)
    x = np.asarray(result.mesh.nodes)
    z = x[:, 2] / H
    base = dt - tau * H / G                                         # the base's motion along d, the same in every row
    u = np.zeros_like(x)
    u[:, 0] = base + z * (dt - base)
    u[:, 2] = -DN * z
    sigma = np.diag([LAM * eps, LAM * eps, (LAM + 2 * G) * eps])
    sigma[0, 2] = sigma[2, 0] = tau
    arrays = result.arrays()
    previous = 0.0
    for k, c_k in enumerate(shifts):
        assert np.max(np.abs(arrays["displacement"][k] - u)) <= 1e-9 * np.max(np.abs(u))
        assert np.max(np.abs(arrays["stress"][k] - sigma)) <= 1e-9 * np.max(np.abs(sigma))
        c = result.engine.steps[k].contact[0]
        assert np.all(np.asarray(c.state) == 2)
        assert np.max(np.abs(np.asarray(c.contact_pressure) - pressure)) <= 1e-9 * pressure
        traction = np.asarray(c.tangential_traction).reshape(-1, 3)
        assert np.max(np.abs(traction - [-tau, 0.0, 0.0])) <= 1e-9 * pressure
        slip = base + c_k                                            # relative to the plane, from the start
        increment = slip - previous
        previous = slip
        assert np.max(np.abs(np.asarray(c.slip_increment).reshape(-1, 3) - [increment, 0, 0])) <= 1e-9 * slip
        assert np.max(np.abs(np.asarray(c.slip).reshape(-1, 3) - [slip, 0, 0])) <= 1e-9 * slip
        force = np.asarray(c.contact_force)
        assert abs(np.hypot(force[0], force[1]) / abs(force[2]) - MU) <= 1e-9
    paired = arrays["contact_paired"] == 1
    assert paired.all() and np.all(arrays["contact_state"][paired] == 2)


# ----------------------------------------------------------------------------- K4
def test_k4_the_rows_of_the_path_are_the_steps_of_the_result():
    three = run(Document.from_dict(block_document(plane_entry([(0, 0, 0), (-1e-3, 0, 0), (-2e-3, 0, 0)]))),
                verbose=False)
    assert len(three.engine.steps) == 3 and three.arrays()["displacement"].shape[0] == 3
    entry = plane_entry([(0, 0, 0)])
    del entry["load_path"]
    entry["load_factors"] = {"values": [0.5, 1.0]}
    two = run(Document.from_dict(block_document(entry)), verbose=False)
    assert len(two.engine.steps) == 2 and [s["load_factor"]["value"] for s in two.summary()["steps"]] == [0.5, 1.0]
    err = _refusal(lambda: Document.from_dict(block_document(plane_entry([(0, 0, 0)] * 2, (0.5, 1.0, 1.0)))).validate())
    assert (err.code, err.path) == ("E-DOMAIN", "physics.slide.load_path.translation.base")
    assert "2 rows, but the load path has 3" in str(err)


# ----------------------------------------------------------------------------- K6
@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    for name in ("solve_frictionless_contact_3d", "solve_frictional_contact_3d", "solve_large_sliding_contact_3d",
                 "solve_large_sliding_frictional_contact_3d"):
        monkeypatch.setattr(galerkin.contact3d, name, boom)


def two_blocks(**entry):
    return {"openphysics": "0.3", "name": "two blocks",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10.5},
                "background": {"material": None},
                "features": [{"name": "lower", "type": "box", "xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10,
                              "zmin": 0, "zmax": 5, "material": "m"},
                             {"name": "upper", "type": "box", "xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10,
                              "zmin": 5.5, "zmax": 10.5, "material": "m"}]}}},
            "materials": {"m": {"youngs_modulus": "1 GPa", "poisson_ratio": NU}},
            "physics": {"pair": {"type": "mechanics.contact3d", "sliding": "large",
                                 "supports": {"lower.z0": "fixed"},
                                 "prescribed_displacement": {"upper.z1": {"x": "0 mm", "y": "0 mm", "z": "-1 mm"}},
                                 "contact": {"face": {"slave": "upper.z0", "master": "lower.z1"}}, **entry}},
            "mesh": {"element_size": "2.5 mm"}}


def _faced_away():
    data = block_document(plane_entry([(0, 0, 0)]))
    data["physics"]["slide"]["contact"]["base"]["rigid_plane"]["normal"] = [0, 0, -1]
    return data


def _moved_twice():
    data = block_document(plane_entry([(0, 0, 0)]))
    data["physics"]["slide"]["contact"]["base"]["rigid_plane"]["displacement"] = ["0 mm", "0 mm", "1 mm"]
    return data


def _small_frictionless():
    data = block_document(plane_entry([(0, 0, 0)]))
    data["physics"]["slide"]["sliding"] = "small"
    return data


REFUSALS = [
    (lambda: two_blocks(load_path={"translation": {"face": [["0 mm", "0 mm", "0 mm"]]}}), "E-CONTRACT",
     "physics.pair.load_path.translation.face", "only a rigid surface is translated"),
    (lambda: two_blocks(load_path={"translation": {"other": [["0 mm", "0 mm", "0 mm"]]}}), "E-SELECTION-UNKNOWN",
     "physics.pair.load_path.translation.other", "no contact pair of that name"),
    (lambda: two_blocks(load_path={"load_factor": {"values": [1.0]}, "speed": 1}), "E-KEY-UNKNOWN",
     "physics.pair.load_path.speed", None),
    (_small_frictionless, "E-CONTRACT", "physics.slide.load_path", "takes no load path"),
    (_moved_twice, "E-CONTRACT", "physics.slide.load_path.translation.base", "not both"),
    (_faced_away, "E-CONTRACT", "physics.slide.contact.base.rigid_plane.normal", "points away from the slave"),
]


@pytest.mark.parametrize("make,code,path,words", REFUSALS, ids=[str(i) for i in range(len(REFUSALS))])
def test_k6_refusals_by_name(make, code, path, words, no_solve):
    err = _refusal(lambda: run(Document.from_dict(make()), verbose=False))
    assert (err.code, err.path) == (code, path)
    assert words is None or words in str(err)


# ----------------------------------------------------------------------------- K9
def test_k9_a_block_slid_three_widths_keeps_its_normal_force_in_every_row():
    """The plane pushes up by DN in every row; the top face, held, carries the block three widths along x."""
    rows = 7
    entry = plane_entry([(0.0, 0.0, DN)] * rows, [k / (rows - 1) for k in range(rows)], (3 * W, 0.0, 0.0))
    result = run(Document.from_dict(block_document(entry)), verbose=False)
    normal = np.array([s.contact[0].contact_force[2] for s in result.engine.steps])
    assert normal[0] > 0 and np.max(np.abs(normal - normal[0])) <= 1e-9 * normal[0]
    assert np.all(result.arrays()["contact_paired"] == 1)


def test_k9_a_plane_moved_by_its_own_displacement_reaches_as_far_as_by_the_table():
    """Post hoc (code review): the plane carried 18 mm along -x under a held block, written as the table's translation
    and as the plane's own displacement scaled by the factors; the same force in every row, every node paired. Before
    the fix the second lost the contact at the fourth row without a word."""
    factors = [0.2, 0.4, 0.6, 0.8, 1.0]
    table = plane_entry([(-18e-3 * f, 0.0, DN * f) for f in factors], factors, (0.0, 0.0, 0.0))
    own = plane_entry([(0.0, 0.0, 0.0)], None, (0.0, 0.0, 0.0))
    own["load_path"] = {"load_factor": {"values": factors}}
    own["contact"]["base"]["rigid_plane"]["displacement"] = ["-18 mm", "0 mm", _mm(DN)]
    a = run(Document.from_dict(block_document(table)), verbose=False)
    b = run(Document.from_dict(block_document(own)), verbose=False)
    fa = np.array([s.contact[0].contact_force[2] for s in a.engine.steps])
    fb = np.array([s.contact[0].contact_force[2] for s in b.engine.steps])
    assert np.all(fa > 0) and np.max(np.abs(fb - fa)) <= 1e-9 * np.max(fa)
    assert np.all(b.arrays()["contact_paired"] == 1)


def cap_over(points, h, centre, radius):
    """A rigid sphere's 60 degree cap above a slave face normal to +z, built here: a grid of spacing s = h/4 over the
    x-y rectangle of ``points`` grown by 4 s, the cells whose corners lie within R sin 60 degrees of the axis, two triangles
    per cell, wound to face -z."""
    s = h / 4
    lo = points[:, :2].min(axis=0) - 4 * s
    hi = points[:, :2].max(axis=0) + 4 * s
    n = [max(int(math.ceil((hi[k] - lo[k]) / s)), 1) for k in range(2)]
    xs, ys = np.linspace(lo[0], hi[0], n[0] + 1), np.linspace(lo[1], hi[1], n[1] + 1)
    limit = (radius * math.sin(math.radians(60))) ** 2
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    rho2 = (X - centre[0]) ** 2 + (Y - centre[1]) ** 2
    ok = rho2 <= limit
    index = np.arange(X.size).reshape(X.shape)
    keep = ok[:-1, :-1] & ok[1:, :-1] & ok[1:, 1:] & ok[:-1, 1:]
    i, j = np.nonzero(keep)
    tri = np.concatenate([np.stack([index[i, j], index[i + 1, j], index[i + 1, j + 1]], 1),
                          np.stack([index[i, j], index[i + 1, j + 1], index[i, j + 1]], 1)])
    pts = np.column_stack([X.ravel(), Y.ravel(), centre[2] - np.sqrt(np.maximum(radius ** 2 - rho2.ravel(), 0.0))])
    p = pts[tri]
    up = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])[:, 2] > 0
    tri[up] = tri[up][:, [0, 2, 1]]
    used, local = np.unique(tri, return_inverse=True)
    return pts[used], local.reshape(-1, 3)


SPHERE_R, SPHERE_PRESS, DRAG = 10e-3, 0.05e-3, 5e-3


def dragged_sphere(rows=3, size="1 mm"):
    path = [(DRAG * k / (rows - 1), 0.0, -SPHERE_PRESS) for k in range(rows)]
    entry = {"supports": {"z0": "fixed"},
             "contact": {"ball": {"slave": "z1", "rigid_sphere": {
                 "center": ["3.5 mm", "3 mm", _mm(H + SPHERE_R)], "radius": _mm(SPHERE_R)}}},
             "load_path": {"translation": {"ball": [[_mm(v) for v in row] for row in path]}}}
    return block_document(entry, length=12e-3, width=6e-3, size=size), path


@pytest.mark.filterwarnings("ignore::galerkin.contact3d.CoarseContactWarning")     # the direct call's; a = 0.7 h
def test_k9_a_dragged_sphere_equals_the_engine_with_a_cap_over_the_whole_path():
    """A sphere (R 10 mm) pressed 0.05 mm into a held 12 x 6 x 3 mm block and dragged 5 mm along x in three rows."""
    data, path = dragged_sphere()
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    mesh = build_thermal3d_mesh(data)
    slave = np.asarray(mesh.tagged_faces["z1"])
    held = {(int(n), c): 0.0 for n in np.unique(mesh.tagged_faces["z0"]) for c in range(3)}
    body_mesh = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=list(mesh.region_names),
                       tagged_faces={**{k: v for k, v in mesh.tagged_faces.items() if k != "z1"}, "slave": slave})
    points = np.asarray(mesh.nodes)[np.unique(slave)]
    h = 1e-3
    cloud = reach(points, [(1.0, np.asarray(t)) for t in path], np.zeros((1, 3)), 2 * h)
    si = Document.from_dict(copy.deepcopy(data)).si["physics"]["slide"]
    centre = [float(v) for v in si["contact"]["ball"]["rigid_sphere"]["center"]]
    path = [[float(v) for v in row] for row in si["load_path"]["translation"]["ball"]]
    nodes, tri = cap_over(cloud, h, centre, SPHERE_R)
    assert len(tri) == result.summary()["contact"]["ball"]["rigid_triangles"]
    body = ElasticBody3D(body_mesh, youngs_modulus={"m": E}, poisson_ratio={"m": NU},
                         prescribed_displacement=dict(sorted(held.items())), body_force_density=None, traction=None)
    steps = [ContactLoadStep3D([body], [ContactPair3D((0, "slave"), RigidSurface3D(
        nodes, tri, prescribed_displacement=list(t)))]) for t in path]
    direct = solve_large_sliding_contact_3d(steps)
    assert _engine_sha(result.engine) == _engine_sha(direct)
    # no row has an active node within one grid spacing of the edge of the kind's cap
    kind_nodes = result.rigid["ball"][0]
    lo, hi = kind_nodes[:, :2].min(axis=0) + h / 4, kind_nodes[:, :2].max(axis=0) - h / 4
    arrays = result.arrays()
    ids = arrays["contact_node_ids"]
    x = np.asarray(result.mesh.nodes)[ids]
    for k, t in enumerate(path):
        active = arrays["contact_active"][k] == 1
        at = (x + arrays["displacement"][k][ids])[active][:, :2] - np.asarray(t)[:2]
        assert len(at) and np.all((at > lo) & (at < hi))


# ----------------------------------------------------------------------------- K5
def strict_run(tree, folder, *flags):
    folder.mkdir()
    path = folder / "model.json"
    path.write_text(json.dumps(tree), encoding="utf-8")
    code = main(["run", *flags, "-q", str(path), "-o", str(folder / "out")])
    return code, json.loads((folder / "out" / "summary.json").read_text(encoding="utf-8"))


def clamped_strip():
    """A strip 1 x 0.1 x 0.05 m clamped at both ends, pressed by one thickness at mid-span by a rigid sphere (R 0.3 m)
    in four rows."""
    return {"openphysics": "0.3", "name": "clamped strip",
            "geometry": {"version": 1, "components": {"strip": {
                "dimension": "3d", "length_unit": "m",
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 0.1, "zmin": 0, "zmax": 0.05},
                "background": {"material": None},
                "features": [{"name": "strip", "type": "layers", "z0": 0,
                              "layers": [{"name": "body", "thickness": 0.05, "material": "m"}]}]}}},
            "materials": {"m": {"youngs_modulus": "1 GPa", "poisson_ratio": 0.0}},
            "physics": {"press": {"type": "mechanics.contact3d", "sliding": "large",
                                  "supports": {"left": "fixed", "right": "fixed"},
                                  "contact": {"ball": {"slave": "z1", "rigid_sphere": {
                                      "center": ["0.5 m", "0.05 m", "0.35 m"], "radius": "0.3 m"}}},
                                  "load_path": {"translation": {"ball": [
                                      ["0 m", "0 m", f"{-0.05 * k / 4!r} m"] for k in range(1, 5)]}}}},
            "mesh": {"element_size": "0.05 m"}}


def off_the_nodes(press_rows):
    """A rigid sphere (R 50 mm) on a coarse 8 x 8 x 4 mm block off its nodes, pressed by the rows' translations."""
    entry = {"supports": {"z0": "fixed"},
             "contact": {"ball": {"slave": "z1", "rigid_sphere": {"center": ["4.3 mm", "4.2 mm", "54 mm"],
                                                                 "radius": "50 mm"}}},
             "load_path": {"translation": {"ball": [["0 mm", "0 mm", _mm(-v)] for v in press_rows]}}}
    data = block_document(entry, length=8e-3, width=8e-3, height=4e-3, size="2 mm")
    data["name"] = "sphere off the nodes"
    return data


@pytest.mark.filterwarnings("ignore")
def test_k5_a_bent_strip_warns_and_strict_counts_it(tmp_path):
    tree = clamped_strip()
    got, summary = strict_run(tree, tmp_path / "plain", "--strict")
    found = [d for d in summary["diagnostics"] if d["code"] == "W-CONTACT-ROTATION"]
    assert got == 3 and len(found) == 1 and found[0]["path"] == "physics.press.contact"
    assert "95th percentile" in found[0]["message"]
    tree["physics"]["press"]["accept"] = {d["code"]: REASON for d in summary["diagnostics"] if d["severity"] == "warning"}
    got, summary = strict_run(tree, tmp_path / "accepted", "--strict")
    assert got == 0
    assert [d["acknowledged"] for d in summary["diagnostics"] if d["code"] == "W-CONTACT-ROTATION"] == [REASON]


def test_k5_a_sphere_that_no_row_finds_is_refused_at_its_pair():
    err = _refusal(lambda: run(Document.from_dict(off_the_nodes([5e-6, 5e-6])), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", "physics.slide.contact.ball")
    assert "no step finds contact" in str(err)


@pytest.mark.filterwarnings("ignore")
def test_k5_a_sphere_that_one_row_finds_and_the_next_misses_warns_at_its_pair(tmp_path):
    tree = off_the_nodes([0.1e-3, 5e-6])
    got, summary = strict_run(tree, tmp_path / "plain", "--strict")
    found = [d for d in summary["diagnostics"] if d["code"] == "W-CONTACT-MISSED"]
    assert got == 3 and [d["path"] for d in found] == ["physics.slide.contact.ball"]
    assert "step 1" in found[0]["message"]
    tree["physics"]["slide"]["accept"] = {c: REASON for c in {d["code"] for d in summary["diagnostics"]
                                                              if d["severity"] == "warning"}}
    got, summary = strict_run(tree, tmp_path / "accepted", "--strict")
    assert got == 0


def test_k10_each_warning_is_at_the_pair_it_concerns():
    """Two pairs: a rigid plane on one block (found in every row) and a sphere on the other that the second row misses;
    the missed contact is reported at the sphere's pair."""
    data = {"openphysics": "0.3", "name": "two pairs",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 8, "zmin": 0, "zmax": 4},
                "background": {"material": None},
                "features": [{"name": "a", "type": "box", "xmin": 0, "xmax": 8, "ymin": 0, "ymax": 8, "zmin": 0,
                              "zmax": 4, "material": "m"},
                             {"name": "b", "type": "box", "xmin": 12, "xmax": 20, "ymin": 0, "ymax": 8, "zmin": 0,
                              "zmax": 4, "material": "m"}]}}},
            "materials": {"m": {"youngs_modulus": "1 GPa", "poisson_ratio": NU}},
            "physics": {"two": {"type": "mechanics.contact3d", "sliding": "large",
                                "supports": {"a.z0": "fixed", "b.z0": "fixed"},
                                "contact": {
                                    "plane": {"slave": "a.z1", "rigid_plane": {"point": ["0 mm", "0 mm", "4 mm"],
                                                                               "normal": [0, 0, -1]}},
                                    "ball": {"slave": "b.z1", "rigid_sphere": {"center": ["16.3 mm", "4.2 mm",
                                                                                          "54 mm"],
                                                                               "radius": "50 mm"}}},
                                "load_path": {"translation": {
                                    "plane": [["0 mm", "0 mm", "-0.004 mm"]] * 2,
                                    "ball": [["0 mm", "0 mm", "-0.1 mm"], ["0 mm", "0 mm", "-0.005 mm"]]}}}},
            "mesh": {"element_size": "2 mm"}}
    result = run(Document.from_dict(data), verbose=False)
    missed = [d.path for d in result.doc.diagnostics if d.code == "W-CONTACT-MISSED"]
    assert missed == ["physics.two.contact.ball"]



# ----------------------------------------------------------------------------- the cost bound (amendment 2)
def test_the_path_cost_bound_refuses_one_row_past_it(no_solve):
    """The example's block at element size 0.25 mm: the largest row count the work bound takes runs to the solve,
    one row more is refused before it."""
    from simcase import mechanics_nonlinear3d as kind
    data = json.loads((Path(__file__).resolve().parents[2] / "examples" / "simcase"
                       / "sliding_block_on_plane.json").read_text(encoding="utf-8"))
    data["mesh"]["element_size"] = "0.25 mm"
    unknowns = 3 * build_thermal3d_mesh(copy.deepcopy(data)).num_nodes
    per_row = unknowns ** 1.5 / 1e6 + 2 / 1e4
    most = int(kind.MAXIMUM_PATH_WORK // per_row)
    assert 1 < most < kind.MAXIMUM_LOAD_FACTORS

    def with_rows(n):
        d = copy.deepcopy(data)
        d["physics"]["slide"]["load_path"] = {"load_factor": {"values": [k / n for k in range(1, n + 1)]},
                                              "translation": {"base": [["0 mm", "0 mm", "0.003 mm"]] * n}}
        return Document.from_dict(d)
    with pytest.raises(AssertionError, match="a solve ran"):
        run(with_rows(most), verbose=False)
    err = _refusal(lambda: run(with_rows(most + 1), verbose=False))
    assert (err.code, err.path) == ("E-MESH-COUNT", "physics.slide")
    assert f"{most + 1} row(s) x ({unknowns:,} displacement unknowns" in str(err)
    assert f"so at most {most} row(s) pass" in str(err)
    with pytest.raises(DocumentError) as facets:                       # the facets on their own, at one row
        kind._check_path_cost("physics.slide", 369, kind.MAXIMUM_PATH_FACETS + 1, 1)
    assert facets.value.code == "E-MESH-COUNT" and "100,001 facets" in str(facets.value)
    kind._check_path_cost("physics.slide", 369, kind.MAXIMUM_PATH_FACETS, 1)
    # the size bound, checked first: within 200 rows it is crossed only where the work bound is too (U R > 2.5e6
    # needs a work of at least 2.5 sqrt(U) > 250)
    with pytest.raises(DocumentError) as size:
        kind._check_path_cost("physics.slide", 12_500, 0, 201)
    assert size.value.code == "E-MESH-COUNT" and "201 row(s) x 12,500 displacement unknowns = 2,512,500" in str(size.value) and "at most 200 row(s)" in str(size.value)
