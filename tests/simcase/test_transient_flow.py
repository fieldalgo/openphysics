# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.transient_navier_stokes2d`` and ``flow.transient_navier_stokes3d``: transient Navier–Stokes documents.

Registered before the implementation (with amendment 1), never loosened:

- C1: uniform flow U(t) from a piecewise-linear table, prescribed on every side: the velocity is U(t) at every dof
  within 1e-12 of max U, and the pressure gradient is -rho times the engine's BDF2 difference of U within 1e-12
  (relative), at every step, the step after the kink included.
- C2: ``transient_channel_startup.json`` against the start-up series of plane Poiseuille flow on every velocity dof
  with |x - L/2| <= H/2 at t = 0.625, 1.25 and 2.5 s: max |u - u_series| / u_max <= 6e-3 (the bound holds the end
  offset of stress-free ends, see the docs).
- C3 (slow): time order of the C2 document by self-convergence, 25/50/100/200 steps: last two orders >= 1.8.
- C4: byte identity of the document runs against hand-written engine calls on the test's own mesh (2D example, the
  3D example (slow), and three table cases: a body force, a traction, a prescribed velocity held after its table
  ends): identical bytes, else within 1e-12 of the largest magnitude.
- C5: the balances of every example: mass (the summary's ``mass_balance_residual``) <= 1e-10 per instant, and the
  momentum identity with the constant test function, -(total wall force) + int f + sum of tractions - rho int
  (BDF2 difference of u) - rho int (u . grad) u = 0 per step and component, within 1e-10 of the largest term, the
  integrals by an independent quadrature. The force on the fluid is minus the wall force (the force the fluid
  exerts); amendment 1 wrote the wall force with a plus sign, a sign error corrected here, the bound unchanged.

C5 momentum, registered, not met (measured 2026-12-22): the largest imbalance over the steps is 1.91e-10 of the
largest term for ``transient_channel_startup.json`` and 3.16e-10 for ``transient_duct_startup3d.json`` (bound
1e-10). In 2D the imbalance per step follows the engine's final Newton residual of that step (correlation of the
logarithms 0.99; final residuals up to 9.97e-11, the engine's stopping residual 1e-10), so the bound was set at the
solver's own stopping level: the momentum rows are solved to 1e-10 of each row's terms, and their sum over all rows
is compared with the largest integrated term. The imbalances are computed and printed here, not asserted; the mass
balances are asserted.
- P: a ``results.derived`` probe of ``velocity`` at points and a ``time_index`` equals the P2 interpolation of the
  saved field within 1e-12.
- R: refusals with codes. G: determinism, twice in a process and in a fresh process.
"""

import copy
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, DocumentError, run  # noqa: E402
from simcase import flow2d, transient_flow  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"
TINY = 1e-300


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def times(dt, steps):
    return [round(dt * i, 10) for i in range(steps + 1)]


def short_channel(steps=20, dt=0.1):
    doc = example("transient_channel_startup")
    doc["study"]["time"]["values"] = times(dt, steps)
    return doc


def code_of(doc):
    with pytest.raises(DocumentError) as info:
        run(Document.from_dict(doc), verbose=False)
    return info.value.code, info.value.path


@pytest.fixture(scope="module")
def startup():
    return run(Document.from_dict(example("transient_channel_startup")), verbose=False)


@pytest.fixture(scope="module")
def duct():
    return run(Document.from_dict(example("transient_duct_startup3d")), verbose=False)


def compare(a, b, what):
    a, b = np.asarray(a), np.asarray(b)
    assert a.shape == b.shape, what
    if a.tobytes() != b.tobytes():
        scale = max(float(np.max(np.abs(b))), TINY)
        assert float(np.max(np.abs(a - b))) <= 1e-12 * scale, what


# ----------------------------------------------------------------------------- own mesh and quadrature

def own_mesh2d(doc):
    from simcase.thermal_regions import build_region_mesh_03
    mesh, region_materials, _ = build_region_mesh_03(Document.from_dict(doc))
    mesh, _split = flow2d.split_corner_triangles(mesh, list(doc["physics"]["flow"]["prescribed_velocity"]))
    return mesh, region_materials


def p2_values(bary, d):
    if d == 2:
        edges = ((0, 1), (1, 2), (2, 0))
    else:
        edges = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
    vertex = bary * (2 * bary - 1)
    return np.hstack([vertex, np.column_stack([4 * bary[:, a] * bary[:, b] for a, b in edges])]), edges


def integrals(nodes, cells, u, d):
    """``(int u, int (u . grad) u)`` per component of a P2 field on P2 cells, by a degree-4 rule."""
    from galerkin._lagrange import cell_rule
    bary, weights = cell_rule(d, 4)
    values, edges = p2_values(bary, d)
    corners = nodes[cells[:, :d + 1]]
    jac = np.stack([corners[:, k + 1] - corners[:, 0] for k in range(d)], axis=-1)       # (T, d, d)
    measure = np.abs(np.linalg.det(jac)) / (2.0 if d == 2 else 6.0)
    inv = np.linalg.inv(jac)
    grad_l = np.concatenate([-inv.sum(axis=1, keepdims=True), inv], axis=1)              # (T, d+1, d)
    # gradients of the P2 basis at each point: (T, Q, nodes, d)
    g = np.einsum("qi,tid->tqid", 4 * bary - 1, grad_l)
    ge = [4 * (np.einsum("q,td->tqd", bary[:, b], grad_l[:, a]) + np.einsum("q,td->tqd", bary[:, a], grad_l[:, b]))
          for a, b in edges]
    grads = np.concatenate([g, np.stack(ge, axis=2)], axis=2)
    ue = u[cells]                                                                        # (T, nodes, d)
    uq = np.einsum("qn,tnd->tqd", values, ue)
    du = np.einsum("tqnj,tni->tqij", grads, ue)                                          # du_i/dx_j
    conv = np.einsum("tqj,tqij->tqi", uq, du)
    w = measure[:, None] * weights[None, :]
    return np.einsum("tq,tqd->d", w, uq), np.einsum("tq,tqd->d", w, conv), float(measure.sum())


def bdf2(u, k, dt):
    """The engine's difference reaching instant k: backward Euler at k = 1, then BDF2."""
    if k == 1:
        return (u[1] - u[0]) / dt
    return (3 * u[k] - 4 * u[k - 1] + u[k - 2]) / (2 * dt)


# ----------------------------------------------------------------------------- C1

def test_c1_uniform_flow_from_a_table():
    doc = short_channel(steps=10, dt=0.1)
    doc["geometry"]["components"]["channel"]["domain"] = {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1}
    table = {"x": {"waveform": "table", "time": {"unit": "s", "values": [0, 0.5, 1.0]},
                   "values": {"unit": "m/s", "values": [0, 3, 3]}}, "y": "0 m/s"}
    p = doc["physics"]["flow"]
    p["prescribed_velocity"] = {side: copy.deepcopy(table) for side in ("left", "bottom", "right", "top")}
    del p["traction"], p["body_force_density"]
    doc["materials"]["fluid"]["mass_density"] = "2 kg/m^3"
    r = run(Document.from_dict(doc), verbose=False)
    t = r.time
    dt = float(t[1] - t[0])
    exact = np.interp(t, [0, 0.5, 1.0], [0, 3, 3])
    u = r.velocity
    worst = max(float(np.max(np.abs(u[k, :, 0] - exact[k]))) + float(np.max(np.abs(u[k, :, 1])))
                for k in range(1, len(t)))
    assert worst <= 1e-12 * 3
    x = np.asarray(r.mesh.nodes, dtype=float)
    a = np.column_stack([x, np.ones(len(x))])
    for k in range(1, len(t)):
        diff = (exact[1] - exact[0]) / dt if k == 1 else (3 * exact[k] - 4 * exact[k - 1] + exact[k - 2]) / (2 * dt)
        gx, gy, _c = np.linalg.lstsq(a, r.pressure[k - 1], rcond=None)[0]
        scale = max(2 * 3 / dt, TINY)
        assert abs(gx + 2 * diff) <= 1e-12 * scale and abs(gy) <= 1e-12 * scale, (k, gx, -2 * diff)


# ----------------------------------------------------------------------------- C2 and C3

def series(y, t, g=1.0, h=1.0, mu=0.1, rho=1.0, terms=200):
    eta, nu = y / h, mu / rho
    out = eta * (1 - eta)
    for n in range(1, 2 * terms, 2):
        out = out - 8 / (n * np.pi) ** 3 * np.sin(n * np.pi * eta) * np.exp(-(n * np.pi) ** 2 * nu * t / h ** 2)
    return g * h ** 2 / (2 * mu) * out


def test_c2_startup_against_the_series(startup):
    x = startup.node_coordinates
    band = np.abs(x[:, 0] - 3.0) <= 0.5
    umax = 1.0 / (8 * 0.1)
    errors = {}
    for t_ in (0.625, 1.25, 2.5):
        k = int(np.argmin(np.abs(startup.time - t_)))
        assert abs(startup.time[k] - t_) < 1e-12
        u = startup.velocity[k, band, 0]
        errors[t_] = float(np.max(np.abs(u - series(x[band, 1], t_)))) / umax
    assert max(errors.values()) <= 6e-3, errors


@pytest.mark.slow
def test_c3_time_order():
    finals = []
    for steps in (25, 50, 100, 200):
        doc = example("transient_channel_startup")
        doc["study"]["time"]["values"] = times(2.5 / steps, steps)
        finals.append(run(Document.from_dict(doc), verbose=False).velocity[-1])
    diffs = [float(np.max(np.abs(finals[i] - finals[i + 1]))) for i in range(3)]
    orders = [np.log2(diffs[i] / diffs[i + 1]) for i in range(2)]
    print(f"C3: differences {diffs}, orders {orders}")
    assert min(orders) >= 1.8, (diffs, orders)


# ----------------------------------------------------------------------------- C4

def engine2d(doc, prescribed, traction, body):
    from galerkin.transient_navier_stokes import solve_transient_navier_stokes
    mesh, region_materials = own_mesh2d(doc)
    rho = {r: 1.0 for r in region_materials}
    mu = {r: 0.1 for r in region_materials}

    def rest(x, y):
        return np.zeros(np.broadcast(np.asarray(x), np.asarray(y)).shape + (2,))
    return solve_transient_navier_stokes(mesh, mass_density=rho, dynamic_viscosity=mu,
                                         time=np.asarray(doc["study"]["time"]["values"], dtype=float),
                                         initial_velocity=rest, prescribed_velocity=prescribed, traction=traction,
                                         body_force_density=body)


def same(result, solved):
    compare(result.time, solved.time, "time")
    compare(result.velocity, solved.velocity, "velocity")
    compare(result.pressure, solved.pressure, "pressure")
    for tag, v in solved.wall_force_per_depth.items():
        compare(result.wall_force[tag], v, f"wall force {tag}")
    for tag, v in result.flow_rate.items():
        compare(v, solved.volumetric_flow_rate_per_depth[tag], f"flow rate {tag}")


def test_c4_example_matches_the_engine(startup):
    doc = example("transient_channel_startup")
    solved = engine2d(doc, {"bottom": (0.0, 0.0), "top": (0.0, 0.0)}, {"left": (0.0, 0.0), "right": (0.0, 0.0)},
                      (1.0, 0.0))
    same(startup, solved)


def interp(ts, vs):
    return lambda t: float(np.interp(float(t), ts, vs))


def field2d(fx, fy):
    def value(x, y, t):
        out = np.empty(np.broadcast(np.asarray(x), np.asarray(y)).shape + (2,))
        out[...] = (fx(t), fy(t))
        return out
    return value


def test_c4_body_force_table():
    doc = short_channel()
    doc["physics"]["flow"]["body_force_density"] = {
        "x": {"waveform": "table", "time": {"unit": "s", "values": [0, 1, 2]},
              "values": {"unit": "N/m^3", "values": [0, 1, 0.5]}}, "y": "0 N/m^3"}
    r = run(Document.from_dict(doc), verbose=False)
    solved = engine2d(doc, {"bottom": (0.0, 0.0), "top": (0.0, 0.0)}, {"left": (0.0, 0.0), "right": (0.0, 0.0)},
                      field2d(interp([0, 1, 2], [0, 1, 0.5]), lambda t: 0.0))
    same(r, solved)


def test_c4_traction_table():
    doc = short_channel()
    p = doc["physics"]["flow"]
    del p["body_force_density"]
    p["traction"]["left"] = {"x": {"waveform": "table", "time": {"unit": "s", "values": [0, 0.5]},
                                   "values": {"unit": "Pa", "values": [0, 0.6]}}, "y": "0 Pa"}
    r = run(Document.from_dict(doc), verbose=False)
    solved = engine2d(doc, {"bottom": (0.0, 0.0), "top": (0.0, 0.0)},
                      {"left": field2d(interp([0, 0.5], [0, 0.6]), lambda t: 0.0), "right": (0.0, 0.0)}, None)
    same(r, solved)
    assert float(r.flow_rate["left"][-1]) < 0                      # the pushed end takes fluid in


def test_c4_prescribed_velocity_held_after_its_table():
    doc = short_channel()                                          # 0 to 2 s
    p = doc["physics"]["flow"]
    del p["body_force_density"]
    p["prescribed_velocity"]["top"] = {"x": {"waveform": "table", "time": {"unit": "s", "values": [0, 1]},
                                             "values": {"unit": "m/s", "values": [0, 0.4]}}, "y": "0 m/s"}
    r = run(Document.from_dict(doc), verbose=False)
    top = field2d(interp([0, 1], [0, 0.4]), lambda t: 0.0)
    solved = engine2d(doc, {"bottom": (0.0, 0.0), "top": lambda x, y, t: top(x, y, t)},
                      {"left": (0.0, 0.0), "right": (0.0, 0.0)}, None)
    same(r, solved)
    points = flow2d.boundary_points(r.mesh, "top")
    held = [i for i, xy in enumerate(r.node_coordinates.tolist()) if any(np.all(np.asarray(xy) == points, axis=1))]
    late = r.time > 1.0
    assert late.any() and np.all(r.velocity[late][:, held, 0] == 0.4)


@pytest.mark.slow
def test_c4_duct_matches_the_engine(duct):
    from galerkin import QuadraticMesh3D
    from galerkin.transient_navier_stokes3d import solve_transient_navier_stokes_3d
    from simcase import flow3d, thermal3d as t3
    doc = Document.from_dict(example("transient_duct_startup3d"))
    doc.validate()
    mesh, _route, built = t3.build(doc)
    tagged, tag_of = flow3d.tagged_mesh(doc, mesh, built)
    names = list(doc.si["physics"]["flow"]["prescribed_velocity"])
    solve_mesh, _split = flow3d.split_corner_tetrahedra(tagged, [tag_of[b] for b in names])
    quadratic = QuadraticMesh3D(solve_mesh)
    ramp = interp([0, 0.2], [0, 0.01])
    inlet = {tuple(pt) for pt in quadratic.nodes[np.unique(quadratic.tagged_faces[tag_of["z0"]])].tolist()}

    def inlet_value(points, t):
        out = np.zeros((len(points), 3))
        out[:, 2] = ramp(t)
        return out

    def wall(points, t):                                           # a point the inlet holds keeps the inlet's value
        points = np.asarray(points, dtype=float).reshape(-1, 3)
        out = np.zeros((len(points), 3))
        out[[tuple(pt) in inlet for pt in points.tolist()], 2] = ramp(t)
        return out
    regions = {r: None for r in solve_mesh.region_names}
    solved = solve_transient_navier_stokes_3d(
        quadratic, mass_density={r: 1000.0 for r in regions}, dynamic_viscosity={r: 1e-3 for r in regions},
        time=np.asarray(example("transient_duct_startup3d")["study"]["time"]["values"], dtype=float),
        initial_velocity=lambda pts: np.zeros((len(pts), 3)),
        prescribed_velocity={"z0": inlet_value, **{tag_of[b]: wall for b in names if b != "z0"}},
        traction={tag_of["z1"]: (0.0, 0.0, 0.0)})
    compare(duct.velocity, solved.velocity, "velocity")
    compare(duct.pressure, solved.pressure, "pressure")
    for b in names:
        compare(duct.wall_force[b], solved.wall_force[tag_of[b]], f"wall force {b}")


# ----------------------------------------------------------------------------- C5

def test_c5_startup_balances(startup):
    s = startup.summary()
    assert max(s["mass_balance_residual"]["values"]) <= 1e-10
    mesh = startup.mesh
    top, bottom = (set(np.asarray(mesh.boundary_edges[t]).ravel().tolist()) for t in ("top", "bottom"))
    assert not top & bottom                                        # no dof in two names: the sum counts each once
    nodes, cells, u = startup.node_coordinates, startup.cells, startup.velocity
    t = startup.time
    dt = float(t[1] - t[0])
    worst = 0.0
    for k in range(1, len(t)):
        force = sum(v[k - 1] for v in startup.wall_force.values())
        mass, _c, area = integrals(nodes, cells, bdf2(u, k, dt), 2)
        _m, conv, _a = integrals(nodes, cells, u[k], 2)
        body = np.array([1.0, 0.0]) * area
        terms = [-force, body, -1.0 * mass, -1.0 * conv]
        scale = max(float(np.max(np.abs(np.array(terms)))), TINY)
        worst = max(worst, float(np.max(np.abs(sum(terms)))) / scale)
    assert worst <= 1e-10


@pytest.mark.slow
def test_c5_duct_balances(duct):
    from galerkin.transient_navier_stokes3d import _Transient
    s = duct.summary()
    assert max(s["mass_balance_residual"]["values"]) <= 1e-10
    kw = duct.solver_arguments
    t = duct.time
    dt = float(t[1] - t[0])
    rho, mu = (set(kw[k].values()) for k in ("mass_density", "dynamic_viscosity"))
    assert len(rho) == len(mu) == 1                                # one fluid: the engine's scalars
    problem = _Transient(duct.quadratic, rho.pop(), mu.pop(), kw["prescribed_velocity"],
                         kw["traction"], kw["body_force_density"], float(t[0]))
    u, p = duct.velocity, duct.pressure
    flat = u.reshape(len(t), -1)
    keys = problem.setup.keys
    nodes, cells = duct.node_coordinates, duct.cells
    worst = 0.0
    for k in range(1, len(t)):
        if k == 1:
            coefficient, history = 1.0 / dt, problem.M @ flat[0] / dt
        else:
            coefficient, history = 1.5 / dt, problem.M @ (2.0 * flat[k - 1] - 0.5 * flat[k - 2]) / dt
        problem.at_time(float(t[k]))
        momentum, _ = problem.momentum(flat[k], p[k - 1], coefficient, history)
        force = np.zeros(3)
        np.add.at(force, keys % 3, -momentum[keys])                # the total reaction: each dof once
        mass, _c, _v = integrals(nodes, cells, bdf2(u, k, dt), 3)
        _m, conv, _v = integrals(nodes, cells, u[k], 3)
        terms = [-force, -1000.0 * mass, -1000.0 * conv]
        scale = max(float(np.max(np.abs(np.array(terms)))), TINY)
        worst = max(worst, float(np.max(np.abs(sum(terms)))) / scale)
    assert worst <= 1e-10


# ----------------------------------------------------------------------------- P

def test_p_derived_probe(startup, tmp_path):
    from simcase.derived import evaluate, load_result
    out = startup.save(tmp_path / "startup")
    points = np.array([[3.0, 0.5], [1.3, 0.21], [5.9, 0.97]])
    value = evaluate(load_result(out), [{"name": "u", "type": "probe", "field": "velocity",
                                         "points": points.tolist(), "time_index": 40}])["u"]["value"]
    nodes, cells, u = startup.node_coordinates, startup.cells, startup.velocity[40]
    for point, got in zip(points, value):
        corners = nodes[cells[:, :3]]
        jac = np.stack([corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]], axis=-1)
        lam = np.linalg.solve(jac, (point - corners[:, 0])[..., None])[..., 0]
        bary = np.column_stack([1 - lam.sum(axis=1), lam])
        inside = np.flatnonzero(bary.min(axis=1) >= -1e-12)
        e = inside[np.argmax(bary[inside].min(axis=1))]
        values, _ = p2_values(bary[e][None, :], 2)
        own = values[0] @ u[cells[e]]
        assert np.max(np.abs(np.asarray(got) - own)) <= 1e-12 * max(float(np.max(np.abs(u))), TINY)


# ----------------------------------------------------------------------------- R

def axisymmetric():
    doc = short_channel(2)
    doc["geometry"]["components"]["channel"]["dimension"] = "axisymmetric"
    del doc["geometry"]["components"]["channel"]["depth"]
    return doc


def null_component():
    doc = short_channel(2)
    doc["physics"]["flow"]["prescribed_velocity"]["top"] = [None, "0 m/s"]
    return doc


def table_on_initial():
    doc = short_channel(2)
    doc["physics"]["flow"]["initial_velocity"] = {"x": "0 m/s", "y": "0 m/s"}
    return doc


def too_many():
    doc = short_channel(2)
    doc["study"]["time"]["values"] = times(1e-4, transient_flow.MAXIMUM_TIMES)
    return doc


def non_uniform():
    doc = short_channel(2)
    doc["study"]["time"]["values"] = [0, 0.1, 0.3]
    return doc


def unknown_key():
    doc = short_channel(2)
    doc["physics"]["flow"]["newton_tolerance"] = 1e-8
    return doc


def wrong_unit():
    doc = short_channel(2)
    doc["physics"]["flow"]["prescribed_velocity"]["top"] = ["0 Pa", "0 m/s"]
    return doc


def refused_key():
    doc = short_channel(2)
    doc["physics"]["flow"]["element_order"] = 1
    return doc


def wrong_dimension():
    doc = short_channel(2)
    doc["physics"]["flow"]["type"] = "flow.transient_navier_stokes3d"
    return doc


def missing_component():
    doc = short_channel(2)
    doc["physics"]["flow"]["body_force_density"] = {"x": "1 N/m^3"}
    return doc


def steady_study():
    doc = short_channel(2)
    doc["study"] = {"type": "single"}
    return doc


@pytest.mark.parametrize("build, code", [
    (axisymmetric, "E-CONTRACT"), (null_component, "E-VALUE-FORM"), (table_on_initial, "E-VALUE-FORM"),
    (too_many, "E-DOMAIN"), (non_uniform, "E-CONTRACT"), (unknown_key, "E-KEY-UNKNOWN"), (wrong_unit, None),
    (refused_key, "E-CONTRACT"), (wrong_dimension, "E-CONTRACT"), (missing_component, "E-KEY-MISSING"),
    (steady_study, "E-CONTRACT")])
def test_r_refusals(build, code):
    got, _path = code_of(build())
    if code is None:
        assert got.startswith("E-UNIT") or got.startswith("E-DIMENSION"), got
    else:
        assert got == code


def test_r_field_size(monkeypatch):
    monkeypatch.setattr(transient_flow, "MAXIMUM_FIELD_BYTES", 1000)
    got, path = code_of(short_channel(2))
    assert (got, path) == ("E-DOMAIN", "physics.flow")


# ----------------------------------------------------------------------------- G

DIGEST = """
def digest(result):
    import hashlib
    import numpy as np
    h = hashlib.sha256()
    for name, a in result.arrays().items():
        h.update(name.encode())
        h.update(np.ascontiguousarray(a).tobytes())
    for v in (*result.wall_force.values(), *result.flow_rate.values()):
        h.update(np.ascontiguousarray(v).tobytes())
    return h.hexdigest()
"""
exec(DIGEST)


def test_g_determinism(tmp_path):
    doc = short_channel(10)
    first, second = (digest(run(Document.from_dict(doc), verbose=False)) for _ in range(2))
    assert first == second
    path = tmp_path / "doc.json"
    path.write_text(json.dumps(doc), encoding="utf-8")
    code = (DIGEST + "\nimport json\nfrom simcase import Document, run\n"
            f"print(digest(run(Document.from_dict(json.load(open({str(path)!r}))), verbose=False)))\n")
    # the fresh process imports what this one does (the root conftest puts the checkout's packages first)
    env = {**os.environ, "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS", "1"),
           "PYTHONPATH": os.pathsep.join(p for p in sys.path if p)}
    out = subprocess.run([sys.executable, "-c", code], cwd=ROOT, env=env, capture_output=True, text=True, check=True)
    assert out.stdout.strip().splitlines()[-1] == first


# ---------------------------------------------------------------------------------------------- long steps

def pressed(steps, inlet=False, **extra):
    """Water-like fluid (nu = 1e-6 m^2/s) at rest in a channel of 2 x 1 mm, pushed by 0.01 Pa from time 0 for 0.4 s; or by a
    velocity at the inlet."""
    entry = {"type": "flow.transient_navier_stokes2d", "prescribed_velocity": {b: ["0 m/s", "0 m/s"] for b in ("bottom", "top")},
             "traction": {"left": ["0.01 Pa", "0 Pa"], "right": ["0 Pa", "0 Pa"]}, **extra}
    if inlet:
        entry["prescribed_velocity"]["left"] = ["0.4 mm/s", "0 m/s"]
        del entry["traction"]["left"]
    return {"openphysics": "0.3", "name": "pressed", "geometry": {"version": 1, "components": {"channel": {
                "dimension": "2d", "length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1},
                "background": {"material": "fluid"}, "features": []}}},
            "materials": {"fluid": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3", "source": "a test"}},
            "physics": {"flow": entry}, "mesh": {"element_size": "0.25 mm"},
            "study": {"type": "transient", "time": {"unit": "s", "values": [0.4 * i / steps for i in range(steps + 1)]}},
            "results": {"save_fields": False, "plots": False}}


def test_long_steps_are_w_time_step():
    """Four steps of 0.1 s, where the flow settles within 1 / (pi^2 nu) = 0.1 s, are off by more than 5 % of the largest speed; 128 are
    not. An inlet that is switched on makes an incompressible flow jump, so a document with one is not judged."""
    def solved(data):
        result = run(Document.from_dict(data), verbose=False)
        return result.velocity, [d for d in result.doc.diagnostics if d.code == "W-TIME-STEP"]
    (coarse, (found,)), (fine, none) = solved(pressed(4)), solved(pressed(128))
    assert np.abs(coarse - fine[::32]).max() > 0.05 * np.linalg.norm(fine, axis=-1).max() and none == []
    assert found.path == "study.time" and "the velocity is off" in found.message and "sudden start" in found.message
    assert "equal steps only" in found.message and "let them grow" not in found.message        # unequal ones are refused
    advised = float(found.message.split("Use steps of ")[1].split(" s")[0])
    assert solved(pressed(int(np.ceil(0.4 / advised))))[1] == []
    assert solved(pressed(4, accept={"W-TIME-STEP": "a trial"}))[1][0].acknowledged == "a trial"
    assert solved(pressed(4, inlet=True))[1] == []


def lid(times, table):
    """The channel of ``pressed`` closed on all sides, its top moved by a table (s, mm/s), read at ``times`` (s)."""
    data = pressed(4)
    entry = data["physics"]["flow"]
    del entry["traction"]
    entry["prescribed_velocity"] = {b: ["0 m/s", "0 m/s"] for b in ("bottom", "left", "right")}
    entry["prescribed_velocity"]["top"] = {"x": {"waveform": "table", "time": {"unit": "s", "values": table[0]},
                                                 "values": {"unit": "mm/s", "values": table[1]}}, "y": "0 m/s"}
    data["study"]["time"]["values"] = times
    return data


def test_a_wall_that_follows_its_table_is_not_an_error_of_the_steps():
    """The nodes on the wall are given at every instant, so their change is no part of the estimate."""
    result = run(Document.from_dict(lid([0.1 * k for k in range(5)], ([0, 0.2, 0.4], [0, 1, 0]))), verbose=False)
    top = result.node_coordinates[:, 1] > 1e-3 * (1 - 1e-9)
    held = result._prescribed_nodes(["bottom", "left", "right", "top"])
    x, y = result.node_coordinates.T
    assert np.array_equal(held, (x < 1e-12) | (x > 2e-3 - 1e-12) | (y < 1e-12) | top)
    (found,) = [d for d in result.doc.diagnostics if d.code == "W-TIME-STEP"]
    assert "usually too large where what drives the run changes" in found.message


def test_the_end_of_a_ramp_of_the_wall_is_no_error_of_the_steps():
    """A lid that speeds up to 1 mm/s until 0.626 s and then keeps it, in four steps of 0.4 s: the velocity is within 1 % of a run
    on 64 steps, but the bend of the table at 0.626 s bent the rate and the estimate said 12 %. The differences across an
    isolated point of a table are held back, so the run is not warned; the same history without them still would be."""
    from simcase.time_step_error import time_step_note
    result = run(Document.from_dict(lid([0.4 * k for k in range(5)], ([0, 0.626, 1.6], [0, 1, 1]))), verbose=False)
    assert "W-TIME-STEP" not in {d.code for d in result.doc.diagnostics}
    velocity = result.velocity
    held = result._prescribed_nodes(["bottom", "left", "right", "top"])
    nodes = result.node_coordinates
    args = dict(span=float(np.sqrt((velocity ** 2).sum(axis=-1)).max()), scheme="bdf2",
                memory=4 * float(np.sum(np.ptp(nodes, axis=0) ** 2)) / (np.pi ** 2 * 1e-6),
                exact=np.broadcast_to(held[:, None], velocity[0].shape))
    assert time_step_note(result.time, velocity, **args) is not None
    assert time_step_note(result.time, velocity, **args, bends=[0, 0.626, 1.6]) is None


def test_a_pulse_between_two_study_times_is_said_before_the_solve():
    """A pulse of 40 ms between instants 100 ms apart leaves the fluid at rest without a trace; with its corners among the study
    times it is followed. The missed part of an impulse is exact for straight lines."""
    pulse = ([0.12, 0.14, 0.16], [0, 1, 0])
    even = [0.1 * k for k in range(5)]
    doc = Document.from_dict(lid(even, pulse))
    (found,) = [d for d in doc.diagnostics if d.code == "W-WAVEFORM-SAMPLING"]
    assert found.path == "study.time" and "physics.flow.prescribed_velocity.top.x" in found.message and "100 % of its impulse" in found.message
    assert not np.any(run(doc, verbose=False).velocity)
    good = Document.from_dict(lid(sorted([*even, *pulse[0]]), pulse))
    assert "W-WAVEFORM-SAMPLING" not in {d.code for d in good.diagnostics}
    missed = transient_flow.missed_impulse(np.array([0.0, 1.0, 2.0]), np.array([0.0, 0.5, 1.0, 2.0]), np.array([0.0, 1.0, 0.0, 0.0]))
    assert abs(missed - 1) < 1e-12
    missed = transient_flow.missed_impulse(np.array([0.0, 1.0, 2.0]), np.array([0.0, 0.5, 2.0]), np.array([0.0, 1.0, 1.0]))
    assert abs(missed - 0.25 / 1.75) < 1e-12
