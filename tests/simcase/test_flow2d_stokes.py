# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.stokes2d``: steady creeping flow on 2D material regions, planar and axisymmetric.

The physics of the solve is galerkin's (``tests/galerkin/test_stokes_solver.py``,
``test_axisymmetric_stokes.py``); these are checks of the document route. Registered before the
implementation (with addendum 1, the corner triangle split), never loosened:

- F1: the shipped channel (planar, a post) and pipe (axisymmetric) documents run through ``run`` give the
  velocity and pressure, bit for bit (SHA-256), of a direct galerkin call on the mesh ``run`` handed to it,
  with arguments this test builds itself, its own corner callbacks included.
- F2: closed forms the P2-P1 pair holds exactly, to 1e-10 of their scales: planar Couette with end tractions;
  a hydrostatic box (planar and axisymmetric, zero-mean pressure); axisymmetric rigid translation; the
  corner rule on a driven lid (key order decides the two top corners).
- F3: refusals by code and path, the engine not called for those before the solve; a nonzero net flux
  through a fully prescribed boundary (a real input) refused after meshing at the physics entry.
- F4: Studio's heat routes and 3D run refuse a flow document as they refuse another kind; VTU export
  refuses the layout by name (both measured, then fixed here).
- F5: the corner triangle split: the two shipped documents at ten element sizes solve; the reported count
  equals this test's own count; none remains; region areas are kept; Couette stays exact where it splits.

Conditions of the approval, also checked: a JSON round trip keeps the key order and the result; the split
leaves the document's region mesh (which other kinds read) unsplit; the split is deterministic.
"""

import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.stokes  # noqa: E402
from simcase import Document, DocumentError, run  # noqa: E402
from simcase import flow2d  # noqa: E402
from simcase.thermal_regions import build_region_mesh_03  # noqa: E402

MU = 1e-3          # Pa s
U = 1e-3           # m/s
ROOT_EXAMPLES = {"channel": "flow_channel_post", "pipe": "flow_pipe_axisymmetric"}
EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def shipped(name):
    path = EXAMPLES / f"{ROOT_EXAMPLES[name]}.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    doc["results"]["save_fields"] = False
    return doc


def flow_doc(domain, pv, *, traction=None, body=None, dimension="2d", size="1 mm", mu="0.001 Pa s"):
    comp = {"dimension": dimension, "length_unit": "mm", "domain": dict(zip(("xmin", "xmax", "ymin", "ymax"), domain)),
            "background": {"material": "w"}}
    if dimension == "2d":
        comp["depth"] = "1 m"
    p = {"type": "flow.stokes2d", "prescribed_velocity": pv}
    if traction:
        p["traction"] = traction
    if body:
        p["body_force_density"] = body
    return {"openphysics": "0.3", "name": "flow", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"w": {"dynamic_viscosity": mu}}, "physics": {"f": p}, "mesh": {"element_size": size},
            "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


ZERO = ["0 mm/s", "0 mm/s"]


def couette(size="1 mm", H=2.0, L=8.0):
    shear = MU * U / (H * 1e-3)
    return flow_doc((0, L, 0, H), {"bottom": ZERO, "top": ["1 mm/s", "0 mm/s"]}, size=size,
                    traction={"left": ["0 Pa", f"{-shear!r} Pa"], "right": ["0 Pa", f"{shear!r} Pa"]})


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=np.float64)).tobytes()).hexdigest()


def dofs(result):
    """(N + E, 2) coordinates of the P2 degrees of freedom: the nodes, then the edge midpoints."""
    x = np.asarray(result.mesh.nodes, dtype=float)
    e = result.edges
    return np.concatenate([x, 0.5 * (x[e[:, 0]] + x[e[:, 1]])])


# ----------------------------------------------------------------------------- F1

def own_corner_arguments(mesh, prescribed, axisymmetric=False):
    """This test's corner rule, written apart from simcase's: for each name in order, its points (the nodes of
    its edges and the edge midpoints, as galerkin prescribes them); a point an earlier name holds keeps that
    name's value.

    An edge of a horizontal or vertical moving name that ends on a point at rest gets its missing flow back at its
    midpoint: Simpson's rule gives an end 1/6 and the midpoint 4/6 of the edge, so the normal velocity there becomes
    v + v/4, or v + v R/(4 r_m) in the 2 pi r measure (R the end's radius, r_m the midpoint's)."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    first = {}
    out = {}
    for tag, value in prescribed.items():
        edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
        pts = np.vstack([nodes[sorted(set(edges.ravel().tolist()))], (nodes[edges[:, 0]] + nodes[edges[:, 1]]) / 2])
        keys = [(float(a), float(b)) for a, b in pts]
        shared = {k: first[k] for k in keys if k in first}
        for a, b in edges.tolist():
            for end, other in ((a, b), (b, a)):
                rest = shared.get((float(nodes[end, 0]), float(nodes[end, 1])))
                if rest is None:
                    continue
                n = 0 if nodes[a, 0] == nodes[b, 0] else 1                      # the normal's axis
                assert nodes[a, 1 - n] != nodes[b, 1 - n] and rest[n] == 0.0
                assert (float(nodes[other, 0]), float(nodes[other, 1])) not in shared
                if value[n] != 0.0:
                    mid = (nodes[a] + nodes[b]) / 2
                    ratio = nodes[end, 0] / (4 * mid[0]) if axisymmetric else 0.25
                    moved = list(value)
                    moved[n] = value[n] + value[n] * ratio
                    shared[(float(mid[0]), float(mid[1]))] = tuple(moved)
        if shared:
            def callback(x, y, value=value, shared=shared):
                xs, ys = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
                v = np.tile(np.asarray(value, float), xs.shape + (1,))
                for idx in zip(*np.nonzero(np.ones(xs.shape, dtype=bool))):
                    k = (float(xs[idx]), float(ys[idx]))
                    if k in shared:
                        v[idx] = shared[k]
                return v
            out[tag] = callback
        else:
            out[tag] = value
        for k in keys:
            first.setdefault(k, value)
    return out


@pytest.mark.parametrize("name", ["channel", "pipe"])
def test_f1_bit_equal_to_a_direct_call(name, monkeypatch):
    calls = []
    original = galerkin.stokes.solve_stokes

    def spy(mesh, **kwargs):
        calls.append((mesh, kwargs))
        return original(mesh, **kwargs)
    monkeypatch.setattr(galerkin.stokes, "solve_stokes", spy)
    doc = shipped(name)
    result = run(Document.from_dict(doc), verbose=False)
    (mesh, kwargs), = calls
    p = doc["physics"]["flow"]
    to_si = {"mm/s": 1e-3, "m/s": 1.0, "Pa": 1.0}

    def vec(v):
        return tuple(float(s.split()[0]) * to_si[s.split()[1]] for s in v)
    own = {"dynamic_viscosity": {r: float(doc["materials"][next(iter(doc["materials"]))]["dynamic_viscosity"].split()[0])
                                 for r in mesh.region_names},
           "prescribed_velocity": own_corner_arguments(mesh, {t: vec(v) for t, v in p["prescribed_velocity"].items()},
                                                       name == "pipe"),
           "traction": {t: vec(v) for t, v in p.get("traction", {}).items()} or None,
           "body_force_density": None,
           "coordinate_system": "axisymmetric" if name == "pipe" else "cartesian"}
    assert set(own) == set(kwargs)
    direct = original(mesh, **own)
    assert sha(result.velocity) == sha(direct.velocity)
    assert sha(result.pressure) == sha(direct.pressure)


# ----------------------------------------------------------------------------- F2

@pytest.mark.parametrize("size", ["1 mm", "0.5 mm"])
def test_f2_couette_is_exact(size):
    H = 2e-3
    r = run(Document.from_dict(couette(size)), verbose=False)
    x = dofs(r)
    assert np.max(np.abs(r.velocity - np.stack([U * x[:, 1] / H, 0 * x[:, 1]], axis=1))) <= 1e-10 * U
    assert np.max(np.abs(r.pressure)) <= 1e-10 * MU * U / H
    s = r.summary()
    assert s["volumetric_flow_rate_per_depth"]["right"]["value"] == pytest.approx(U * H / 2, rel=1e-10)
    lower = s["wall_shear_stress_range"]["bottom"]
    for end in ("minimum", "maximum"):
        assert abs(lower[end]["value"]) == pytest.approx(MU * U / H, rel=1e-10)
    assert s["pressure_gauge"] == "set by the traction boundaries"


@pytest.mark.parametrize("dimension", ["2d", "axisymmetric"])
def test_f2_hydrostatic_box(dimension):
    f, H = 9810.0, 4e-3
    walls = {"bottom": ZERO, "top": ZERO, "right": ZERO} if dimension == "axisymmetric" else \
        {"bottom": ZERO, "top": ZERO, "left": ZERO, "right": ZERO}
    domain = (0, 2, 0, 4) if dimension == "axisymmetric" else (0, 4, 0, 4)
    r = run(Document.from_dict(flow_doc(domain, walls, body=["0 N/m^3", f"{-f!r} N/m^3"], dimension=dimension,
                                        size="0.8 mm")), verbose=False)
    y = np.asarray(r.mesh.nodes)[:, 1]
    assert np.max(np.abs(r.velocity)) <= 1e-10 * f * H * H / MU
    assert np.max(np.abs(r.pressure - (-f * (y - H / 2)))) <= 1e-10 * f * H
    assert r.summary()["pressure_gauge"] == "zero mean"


def test_f2_axisymmetric_rigid_translation():
    lift = ["0 mm/s", "1 mm/s"]
    r = run(Document.from_dict(flow_doc((0, 2, 0, 4), {"bottom": lift, "top": lift, "right": lift},
                                        dimension="axisymmetric", size="0.8 mm")), verbose=False)
    assert np.max(np.abs(r.velocity - np.array([0.0, U]))) <= 1e-10 * U
    assert np.max(np.abs(r.pressure)) <= 1e-10 * MU * U / 2e-3


def lid(order):
    walls = {"left": ZERO, "right": ZERO, "bottom": ZERO}
    top = {"top": ["1 mm/s", "0 mm/s"]}
    pv = {**walls, **top} if order == "walls first" else {**top, **walls}
    return flow_doc((0, 1, 0, 1), pv, size="0.25 mm")


@pytest.mark.parametrize("order", ["walls first", "lid first"])
def test_f2_key_order_decides_the_lid_corners(order):
    r = run(Document.from_dict(lid(order)), verbose=False)
    x = dofs(r)
    corners = [int(np.flatnonzero((x[:, 0] == c) & (x[:, 1] == 1e-3))[0]) for c in (0.0, 1e-3)]
    inside = np.flatnonzero((x[:, 1] == 1e-3) & (x[:, 0] > 0) & (x[:, 0] < 1e-3))
    expected = np.zeros(2) if order == "walls first" else np.array([U, 0.0])
    for c in corners:
        assert np.array_equal(r.velocity[c], expected)
    assert np.all(r.velocity[inside] == np.array([U, 0.0]))
    taken = r.summary()["corner_points_taken_from"]
    if order == "walls first":
        assert taken["top"] == {"left": 1, "right": 1}
    else:
        assert taken["left"] == {"top": 1} and taken["right"] == {"top": 1}


# ----------------------------------------------------------------------------- F3

def _no_engine(monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("the engine was called")
    monkeypatch.setattr(galerkin.stokes, "solve_stokes", refuse)


def _codes(exc):
    found = getattr(exc, "diagnostics", None) or [exc]
    return {(getattr(d, "code", None), getattr(d, "path", None)) for d in found}


def _refusal(doc):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    return err.value


def channel():
    return flow_doc((0, 8, 0, 2), {"bottom": ZERO, "top": ZERO, "left": ["1 mm/s", "0 mm/s"]})


def changed(edit):
    def make():
        doc = channel()
        edit(doc)
        return doc
    return make


def axis_doc():
    doc = flow_doc((0, 2, 0, 4), {"right": ZERO, "axis": ZERO}, dimension="axisymmetric")
    return doc


REFUSALS = {
    "no prescribed velocity": (changed(lambda d: d["physics"]["f"].pop("prescribed_velocity")), "E-KEY-MISSING",
                               "physics.f.prescribed_velocity"),
    "unknown boundary": (changed(lambda d: d["physics"]["f"]["prescribed_velocity"].update(nowhere=ZERO)),
                         "E-SELECTION-UNKNOWN", "physics.f.prescribed_velocity.nowhere"),
    "the axis": (axis_doc, "E-CONTRACT", "physics.f.prescribed_velocity.axis"),
    "three components": (changed(lambda d: d["physics"]["f"]["prescribed_velocity"].update(
        bottom=["0 mm/s", "0 mm/s", "0 mm/s"])), "E-VALUE-FORM", "physics.f.prescribed_velocity.bottom"),
    "one name in two keys": (changed(lambda d: d["physics"]["f"].update(traction={"bottom": ["0 Pa", "0 Pa"]})),
                             "E-CONTRACT", "physics.f.traction.bottom"),
    "viscosity 0": (changed(lambda d: d["materials"]["w"].update(dynamic_viscosity="0 Pa s")), "E-DOMAIN",
                    "materials.w.dynamic_viscosity"),
    "no viscosity": (changed(lambda d: d["materials"]["w"].pop("dynamic_viscosity")), "E-PROPERTY-MISSING",
                     "materials.w"),
    "void background": (changed(lambda d: d["geometry"]["components"]["c"]["background"].update(material=None)),
                        None, "geometry.components.c.background.material"),
    "study sweep": (changed(lambda d: d.update(study={"type": "sweep"})), None, "study"),
    "plots": (changed(lambda d: d["results"].update(plots=True)), None, "results.plots"),
    "a heat key": (changed(lambda d: d["physics"]["f"].update(thermal_conductivity="1 W/(m K)")), None,
                   "physics.f.thermal_conductivity"),
    "a flat geometry block": (changed(lambda d: d.update(geometry={
        "length_unit": "mm", "depth": "1 m", "domain": {"xmin": 0, "xmax": 8, "ymin": 0, "ymax": 2},
        "background": {"material": "w"}, "shapes": []})), None, "geometry"),
}


@pytest.mark.parametrize("case", list(REFUSALS))
def test_f3_refused_before_the_solve(case, monkeypatch):
    _no_engine(monkeypatch)
    make, code, path = REFUSALS[case]
    codes = _codes(_refusal(make()))
    assert any(p is not None and p.startswith(path) and (code is None or c == code) for c, p in codes), codes


def test_f3_a_nonzero_net_flux_through_a_closed_boundary_is_refused_at_the_physics_entry():
    doc = flow_doc((0, 4, 0, 2), {"bottom": ZERO, "top": ZERO, "right": ZERO, "left": ["1 mm/s", "0 mm/s"]})
    exc = _refusal(doc)
    assert ("E-CONTRACT", "physics.f") in _codes(exc)
    assert "flux" in str(exc)


# ----------------------------------------------------------------------------- F4

def test_f4_studio_routes_refuse_a_flow_document_as_another_kind():
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    client = TestClient(app)
    try:
        doc = shipped("channel")
        envelope = {"doc": doc, "client_revision": 1, "request_seq": 1}
        for route in ("/api/thermal/validate", "/api/thermal/run"):
            reply = client.post(route, json=envelope)
            assert reply.status_code == 400
            assert reply.json()["error"] == {"code": "unsupported_physics",
                                             "message": "thermal Studio accepts one thermal.steady2d entry",
                                             "path": "physics"}
        reply = client.post("/api/model3d/run", json={"doc": doc})
        assert reply.status_code == 400 and reply.json()["code"] == "E-CONTRACT"
        assert reply.json()["detail"].startswith("Studio's 3D run does not take flow.stokes2d documents yet")
    finally:
        model3d_api.runs.shutdown()
        model3d_api.jobs.shutdown()


def test_f4_vtu_export_refuses_the_layout_by_name(tmp_path):
    from simcase.export import export_fields
    doc = shipped("channel")
    doc["results"]["save_fields"] = True
    out = run(Document.from_dict(doc), verbose=False).save(tmp_path / "o")
    with pytest.raises(ValueError, match="unsupported field layout 'flow2d-taylor-hood-p2p1-v1'"):
        export_fields(out / "fields.npz", tmp_path / "x.vtu")


# ----------------------------------------------------------------------------- F5

SIZES = ["1 mm", "0.8 mm", "0.6 mm", "0.5 mm", "0.45 mm", "0.4 mm", "0.35 mm", "0.3 mm", "0.25 mm", "0.2 mm"]


def _own_count(region_mesh, tags):
    held = set()
    for t in tags:
        held.update(np.asarray(region_mesh.boundary_edges[t]).ravel().tolist())
    return sum(all(v in held for v in tri) for tri in np.asarray(region_mesh.triangles).tolist())


def _areas(mesh):
    x = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.triangles)]
    a = 0.5 * np.abs((x[:, 1, 0] - x[:, 0, 0]) * (x[:, 2, 1] - x[:, 0, 1])
                     - (x[:, 2, 0] - x[:, 0, 0]) * (x[:, 1, 1] - x[:, 0, 1]))
    regions = np.asarray(mesh.regions)
    return {r: float(a[regions == i].sum()) for i, r in enumerate(mesh.region_names)}


@pytest.mark.parametrize("name", ["channel", "pipe"])
def test_f5_the_split_lets_every_size_solve_and_is_counted(name, record_property):
    counts = []
    for size in SIZES:
        doc = shipped(name)
        doc["mesh"]["element_size"] = size
        d = Document.from_dict(doc)
        r = run(d, verbose=False)
        region_mesh = build_region_mesh_03(d)[0]
        tags = list(doc["physics"]["flow"]["prescribed_velocity"])
        expected = _own_count(region_mesh, tags)
        assert r.summary()["split_corner_triangles"] == expected
        assert _own_count(r.mesh, tags) == 0
        before, after = _areas(region_mesh), _areas(r.mesh)
        assert set(before) == set(after)
        for region in before:
            assert after[region] == pytest.approx(before[region], rel=1e-12)
        counts.append(expected)
    record_property("split_counts", counts)
    print(name, "split counts by size", dict(zip(SIZES, counts)))


def test_f5_couette_stays_exact_where_triangles_are_split():
    H = 0.5e-3
    r = run(Document.from_dict(couette("1 mm", H=0.5, L=4.0)), verbose=False)
    assert r.split_corner_triangles > 0
    x = dofs(r)
    assert np.max(np.abs(r.velocity - np.stack([U * x[:, 1] / H, 0 * x[:, 1]], axis=1))) <= 1e-10 * U
    assert np.max(np.abs(r.pressure)) <= 1e-10 * MU * U / H


# ----------------------------------------------------------------------------- conditions of the approval

def test_a_json_round_trip_keeps_the_key_order_and_the_result(tmp_path):
    doc = lid("walls first")
    first = run(Document.from_dict(doc), verbose=False)
    again = json.loads(json.dumps(doc))
    assert list(again["physics"]["f"]["prescribed_velocity"]) == ["left", "right", "bottom", "top"]
    second = run(Document.from_dict(again), verbose=False)
    doc["results"]["save_fields"] = True
    saved = run(Document.from_dict(doc), verbose=False).save(tmp_path / "o")
    model = json.loads((saved / "model.json").read_text(encoding="utf-8"))
    assert list(model["physics"]["f"]["prescribed_velocity"]) == ["left", "right", "bottom", "top"]
    model["results"]["save_fields"] = False
    third = run(Document.from_dict(model), verbose=False)
    for r in (second, third):
        assert sha(r.velocity) == sha(first.velocity) and sha(r.pressure) == sha(first.pressure)
        assert r.summary()["corner_points_taken_from"] == first.summary()["corner_points_taken_from"]


def test_the_split_leaves_the_document_s_region_mesh_unsplit():
    """Another kind reading the same geometry (here the region mesh builder heat and the other region kinds
    use) sees the mesh without the split."""
    doc = couette("1 mm", H=0.5, L=4.0)
    d = Document.from_dict(doc)
    before = build_region_mesh_03(d)[0]
    r = run(d, verbose=False)
    after = build_region_mesh_03(d)[0]
    heat = copy.deepcopy(doc)
    heat["materials"]["w"]["thermal_conductivity"] = "1 W/(m K)"
    heat["physics"] = {"h": {"type": "thermal.steady2d", "prescribed_temperature": {"bottom": "300 K"}}}
    heat_mesh = build_region_mesh_03(Document.from_dict(heat))[0]
    for m in (after, heat_mesh):
        assert sha(m.nodes) == sha(before.nodes) and np.array_equal(m.triangles, before.triangles)
    assert len(r.mesh.nodes) == len(before.nodes) + r.split_corner_triangles
    assert len(r.mesh.triangles) == len(before.triangles) + 2 * r.split_corner_triangles


def test_the_split_is_deterministic():
    a = run(Document.from_dict(couette("1 mm", H=0.5, L=4.0)), verbose=False)
    b = run(Document.from_dict(couette("1 mm", H=0.5, L=4.0)), verbose=False)
    assert sha(a.mesh.nodes) == sha(b.mesh.nodes) and np.array_equal(a.mesh.triangles, b.mesh.triangles)
    assert sha(a.velocity) == sha(b.velocity)
