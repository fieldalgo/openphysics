# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.contact2d`` documents: planar contact on a ``2d`` region component.

Pre-registered checks (2026-12-22, fixed before implementation; never loosened):

- I1: on each of the four routes the run equals the galerkin.contact2d solver called directly on the inputs the kind
  builds, bit for bit (SHA-256 of every engine array). I1b: an engine call built here from the geometry (node-connected
  bodies, edges selected by their coordinates, materials from the document) equals the run to 1e-12.
- I2: the Hertz example written in metres equals the one in millimetres to 1e-10.
- L1: a one-row load path is the document without one, bit for bit (the three routes that take a load path). L2:
  ``translation`` equal to ``displacement * load_factor`` is ``displacement``, bit for bit. L3: ``load_factors`` is
  ``load_path.load_factor``, bit for bit. L4: friction coefficient 0 equals the frictionless route (1e-10 for small
  sliding, 1e-9 for large). L5: large against small sliding on the Hertz example scaled by sigma = 1, 0.1, 0.01: the
  same active set and a relative difference that falls at least 5 times per decade (a decade at or below 1e-9 is met
  at the solver floor).
- R: every refused key and contract rule, with its message and code; engine refusals keep the engine's reason.
- X1 (``contact_cylinder_on_block``, Hertz line contact): the active-node span within 3h of 2a(P), a(P) =
  sqrt(4RP/(pi E*)); the peak pressure within 5 % of sqrt(P E*/(pi R)).
- X2 (``sliding_cylinder_on_block``, mu = 0.3, large sliding): at every translated row every contact node slips with
  |lambda_T| = mu lambda_N to 1e-9 of max lambda_N; the pressure centroid's offset from the axis negative and within
  50 % of -(8/3) gamma a, tan(pi gamma) = mu (1 - 2 nu) / (2 (1 - nu)); the span within 3h of 2a(P) on the sliding line
  a(P) = sqrt(4RP/(pi E* (1 - 4 gamma^2))). Regression values (measured with this engine, not validation): Q/P - mu
  and the centroid's excess over -(8/3) gamma a, each within 10 % of its pinned value.
- X3: two elastic bodies, frictional small sliding along load factors [0.25, 0.5, 1, 0.5], equal
  ``solve_frictional_contact_2d`` on the scaled steps, bit for bit.
- C: the small-sliding warning W-CONTACT-LARGE-SLIDING on both sides of its limit (a rigid cylinder moved 0.5 and 2
  polyline spacings, an elastic master moved 0.5 and 2 of its edges); the Hertz example as written gives none.
- D: a contact that reaches the end of a rigid cylinder's arc is refused; 3a short of the end it runs; an elastic master
  shorter than its slave reports the unpaired slave nodes.
- E: with a geometry depth of 2 mm the totals in N are the per-depth values times 0.002, exactly.
- S: save and read back bit for bit; the command line validates, explains, fixes and runs both examples.

The regression pins of X2 were measured on this implementation's first run of the example (post hoc: set after the
result). The probe that froze the X1 and X2 bounds used a structured mesh; these examples use the region mesher.
"""
import contextlib
import copy
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np
import pytest

import galerkin.contact2d
from galerkin.contact2d import (ContactLoadStep2D, ContactPair2D, ElasticBody2D, RigidSurface2D,
                                solve_frictional_contact_2d, solve_frictionless_contact_2d)
from galerkin.mesh import Mesh
from simcase import Document, DocumentError, run, solve_contact2d
from simcase import mechanics_contact2d as kind
from simcase.thermal_regions import build_region_mesh, handoff_03

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"
X1_PATH, X2_PATH = EXAMPLES / "contact_cylinder_on_block.json", EXAMPLES / "sliding_cylinder_on_block.json"
E, NU, A = 1.0e9, 0.3, 1.0e-3
E_STAR = E / (1 - NU * NU)
H = 0.125e-3
MU = 0.3
GAMMA = math.atan(MU * (1 - 2 * NU) / (2 * (1 - NU))) / math.pi
#: X2 regression pins, measured on this implementation's first run of the example (post hoc)
X2_Q_OVER_P_MINUS_MU = -5.26e-4
X2_CENTROID_EXCESS_OVER_A = 0.0193


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def x1(**physics):
    data = load(X1_PATH)
    entry = data["physics"]["indent"]
    for key, value in physics.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
    return data


def coarse(**physics):
    """The Hertz example on a mesh of 0.5 mm: the route and rule checks, where the numbers do not matter."""
    data = x1(**physics)
    data["mesh"]["element_size"] = "0.5 mm"
    return data


def two(*, dx_top="0 mm", dy_top="-0.502 mm", dx_bottom="0 mm", mu=None, factors=None, sliding=None,
        slave="upper_face", master="lower_face"):
    """Two blocks 0.5 mm apart: a 10 mm x 2.5 mm steel base (bottom fixed) and a 6 mm x 2.5 mm brass lid above it,
    its top moved by (dx_top, dy_top). Their facing boundaries are the tags lower_face and upper_face."""
    phys = {"type": "mechanics.contact2d", "plane": "strain",
            "prescribed_displacement": {"bottom": {"x": dx_bottom, "y": "0 mm"}, "top": {"x": dx_top, "y": dy_top}},
            "contact": {"face": {"slave": slave, "master": master}}}
    if mu is not None:
        phys["friction_coefficient"] = mu
    if factors is not None:
        phys["load_factors"] = factors
    if sliding is not None:
        phys["sliding"] = sliding
    return {"openphysics": "0.3", "name": "two blocks",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": 0.0, "xmax": 10.0, "ymin": 0.0, "ymax": 5.5},
                "background": {"material": "steel"},
                "features": [
                    {"name": "gap", "type": "rect", "x": -1.0, "y": 2.5, "w": 12.0, "h": 0.5, "material": None},
                    {"name": "upper", "type": "rect", "x": 2.0, "y": 3.0, "w": 6.0, "h": 2.5, "material": "brass"},
                    {"name": "air_left", "type": "rect", "x": -1.0, "y": 3.0, "w": 3.0, "h": 3.0, "material": None},
                    {"name": "air_right", "type": "rect", "x": 8.0, "y": 3.0, "w": 3.0, "h": 3.0, "material": None}],
                "finalize": "later_wins",
                "boundary_tags": [{"tag": "lower_face", "select": {"boundary": {"between": ["background", "gap"]}}},
                                  {"tag": "upper_face", "select": {"boundary": {"between": ["upper", "gap"]}}}]}}},
            "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3},
                          "brass": {"youngs_modulus": "100 GPa", "poisson_ratio": 0.34}},
            "mesh": {"element_size": "0.5 mm"},
            "physics": {"pair": phys}}


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(np.asarray(a, dtype=float))
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


SURFACE_KEYS = ("nodes", "coordinates", "contact_pressure", "weighted_gap", "gap", "contact_force_per_depth",
                "contact_width", "tangent", "tangential_traction", "weighted_slip_increment", "slip_increment", "slip",
                "state", "stick_width")


def engine_sha(result):
    """SHA-256 of every array of an engine result (one solve or a table of steps)."""
    parts = []
    for step in getattr(result, "steps", (result,)):
        parts += [np.asarray(x) for field in (step.displacement, step.strain, step.stress, step.applied_force_per_depth,
                                              step.reaction_force_per_depth, step.contact_force_per_depth)
                  for x in field]
        for c in step.contact:
            parts += [getattr(c, k) for k in SURFACE_KEYS if hasattr(c, k)]
            if hasattr(c, "active"):
                parts.append(c.active)
        parts += [step.iterations, step.complementarity_residual]
        for k in ("geometry_iterations", "geometry_change"):
            if hasattr(step, k):
                parts.append(getattr(step, k))
    return _sha(*parts, *getattr(result, "friction_coefficient", ()))


def fields_sha(result):
    f = result.fields
    return {k: _sha(v) for k, v in f.items()}


def _rel(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), np.finfo(float).tiny))


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    first = errors[0] if errors else err.value
    return first.code, first.path, first.message


def refusal(data, solve=False):
    def go():
        doc = Document.from_dict(copy.deepcopy(data))
        doc.validate()
        if solve:
            run(doc, verbose=False)
    return _refusal(go)


def go(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


@pytest.fixture(scope="module")
def example1():
    return go(load(X1_PATH))


@pytest.fixture(scope="module")
def example2():
    return go(load(X2_PATH))


# ----------------------------------------------------------------------------- measures

def last(array, path_format):
    return np.asarray(array)[-1] if path_format else np.asarray(array)


def contact_rows(result):
    """Per step: (x of the slave nodes, state, pressure, tangential traction or None, paired) in node order."""
    f = result.fields
    xy = f["node_coordinates"]
    ids = f["contact_node_ids"]
    path_format = "load_factor" in f
    steps = len(f["load_factor"]) if path_format else 1
    out = []
    for k in range(steps):
        pick = (lambda a: np.asarray(a)[k]) if path_format else (lambda a: np.asarray(a))
        out.append(dict(x=xy[ids, 0], state=pick(f["contact_state"]), pressure=pick(f["contact_pressure"]),
                        tangential=pick(f["tangential_traction"]) if "tangential_traction" in f else None,
                        paired=pick(f["contact_paired"])))
    return out


def x1_measures(result, radius=0.05):
    s = result.summary()
    block = s["steps"][-1]["contact"]["top"]
    P = -block["force_per_depth"]["values"][1]
    a_P = math.sqrt(4 * radius * P / (math.pi * E_STAR))
    row = contact_rows(result)[-1]
    active = row["state"] > 0
    span = float(row["x"][active].max() - row["x"][active].min())
    peak = float(row["pressure"].max())
    hertz_peak = math.sqrt(P * E_STAR / (math.pi * radius))
    return dict(P=P, a_P=a_P, span=span, span_error_h=(span - 2 * a_P) / H, peak=peak, hertz_peak=hertz_peak,
                peak_error=peak / hertz_peak - 1)


def x2_measures(result, radius=0.1):
    s = result.summary()
    rows = contact_rows(result)
    out = []
    for k, (step, row) in enumerate(zip(s["steps"], rows)):
        shift = step["translation"]["top"]["values"][0]
        force = step["contact"]["top"]["force_per_depth"]["values"]
        P, Q = -force[1], force[0]
        a_P = math.sqrt(4 * radius * P / (math.pi * E_STAR * (1 - 4 * GAMMA ** 2)))
        order = np.argsort(row["x"])
        x, p = row["x"][order], row["pressure"][order]
        paired = row["paired"][order] > 0
        x, p = x[paired], p[paired]
        active = row["state"] > 0
        span = float(row["x"][active].max() - row["x"][active].min())
        centroid = float(np.trapezoid(p * x, x) / np.trapezoid(p, x)) - shift
        lam_max = float(row["pressure"].max())
        slip = row["state"] == 2
        local = float(np.abs(np.abs(row["tangential"][slip]) - MU * row["pressure"][slip]).max(initial=0.0) / lam_max)
        out.append(dict(step=k, shift=shift, P=P, Q=Q, a_P=a_P, span=span, span_error_h=(span - 2 * a_P) / H,
                        active=int(active.sum()), slip=int(slip.sum()), local_frame=local,
                        offset_over_a=centroid / a_P, exact_offset_over_a=-8 / 3 * GAMMA,
                        excess_over_a=centroid / a_P + 8 / 3 * GAMMA, q_over_p_minus_mu=Q / P - MU))
    return out


# ----------------------------------------------------------------------------- I1, I1b, I2

ROUTES = {
    "frictionless": lambda: coarse(),
    "frictional": lambda: coarse(friction_coefficient=0.3, load_factors=[0.5, 1.0]),
    "large": lambda: coarse(sliding="large", load_factors=[0.5, 1.0]),
    "large_frictional": lambda: coarse(sliding="large", friction_coefficient=0.3, contact={"top": {
        "slave": "top", "rigid_cylinder": {"center": ["0 mm", "50 mm"], "radius": "50 mm"}}},
        load_path={"translation": {"top": [["0 mm", "-0.02 mm"], ["0.1 mm", "-0.02 mm"], ["0.2 mm", "-0.02 mm"]]}}),
}


@pytest.mark.parametrize("route", sorted(ROUTES))
def test_i1_each_route_equals_the_direct_engine_call_bit_for_bit(route):
    data = ROUTES[route]()
    result = go(data)
    assert result.summary()["route"] == route
    doc = Document.from_dict(copy.deepcopy(data))
    doc.validate()
    mesh, region_materials, _tri = build_region_mesh(handoff_03(doc))
    p = next(iter(doc.si["physics"].values()))
    inputs = kind.contact_inputs(doc, mesh, region_materials)
    function, args, kwargs = kind.solve_inputs(p, inputs)
    name = {"frictionless": "solve_frictionless_contact_2d", "frictional": "solve_frictional_contact_2d",
            "large": "solve_large_sliding_contact_2d",
            "large_frictional": "solve_large_sliding_frictional_contact_2d"}[route]
    assert function is getattr(galerkin.contact2d, name)
    direct = function(*args, **kwargs)
    assert engine_sha(direct) == engine_sha(result.engine)
    steps = getattr(direct, "steps", (direct,))
    u = np.zeros((len(steps), mesh.num_nodes, 2))
    for k, step in enumerate(steps):
        for (_tris, nodes), body in zip(inputs["bodies"], step.displacement):
            u[k, nodes] = body
    saved = result.fields["displacement"]
    assert _sha(saved) == _sha(u if route != "frictionless" else u[0])


def _exterior_edges(triangles):
    count = {}
    for t in triangles.tolist():
        for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            key = (min(a, b), max(a, b))
            count[key] = count.get(key, 0) + 1
    return np.array(sorted(k for k, n in count.items() if n == 1))


def _components(triangles, n):
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for t in triangles.tolist():
        for a in t[1:]:
            ra, rb = find(t[0]), find(a)
            if ra != rb:
                parent[max(ra, rb)] = min(ra, rb)
    used = np.unique(triangles)
    groups = {}
    for v in used.tolist():
        groups.setdefault(find(v), []).append(v)
    return [np.array(g) for g in sorted(groups.values(), key=lambda g: g[0])]


def _arc(centre, radius, h):
    """The registered polyline of a rigid cylinder over a slave facing +y: +-60 degrees at spacing at most h/4."""
    count = int(math.ceil((2 * math.pi / 3) * radius / (0.25 * h))) + 1
    theta = np.linspace(-math.pi / 3, math.pi / 3, count)
    return np.column_stack([centre[0] + radius * np.sin(theta), centre[1] - radius * np.cos(theta)])


def test_i1b_an_independent_build_of_the_hertz_example_equals_the_run(example1):
    data = load(X1_PATH)
    doc = Document.from_dict(copy.deepcopy(data))
    mesh, _region_materials, _tri = build_region_mesh(handoff_03(doc))   # the mesher's nodes and triangles only
    p, t = np.asarray(mesh.nodes), np.asarray(mesh.triangles)
    (body,) = _components(t, len(p))
    local = -np.ones(len(p), dtype=int)
    local[body] = np.arange(len(body))
    ext = _exterior_edges(t)
    top = ext[np.all(np.abs(p[ext, 1]) < 1e-12, axis=1)]
    bottom = np.flatnonzero(np.abs(p[:, 1] + 0.004) < 1e-12)
    m = data["materials"]["block"]
    assert (m["youngs_modulus"], m["poisson_ratio"]) == ("1 GPa", 0.3)
    sub = Mesh(p[body], local[t], {}, {"slave": local[top]})
    elastic = ElasticBody2D(sub, youngs_modulus=E, poisson_ratio=NU,
                            prescribed_displacement={(int(local[i]), c): 0.0 for i in bottom for c in (0, 1)})
    arc = _arc((0.0, 0.05), 0.05, H)
    direct = solve_frictionless_contact_2d([elastic], [ContactPair2D((0, "slave"), RigidSurface2D(
        arc, prescribed_displacement=(0.0, -2.0e-5)))], plane="strain")
    u = np.zeros_like(p)
    u[body] = direct.displacement[0]
    f = example1.fields
    assert _rel(f["displacement"], u) <= 1e-12
    pressure = dict(zip(body[direct.contact[0].nodes].tolist(), direct.contact[0].contact_pressure))
    run_pressure = dict(zip(f["contact_node_ids"].tolist(), f["contact_pressure"]))
    assert set(pressure) <= set(run_pressure)
    keys = sorted(pressure)
    assert _rel([run_pressure[k] for k in keys], [pressure[k] for k in keys]) <= 1e-12


def test_i1b_an_independent_build_of_two_bodies_equals_the_run():
    data = two()
    result = go(data)
    doc = Document.from_dict(copy.deepcopy(data))
    mesh, _rm, _tri = build_region_mesh(handoff_03(doc))
    p, t = np.asarray(mesh.nodes), np.asarray(mesh.triangles)
    bodies = _components(t, len(p))
    assert len(bodies) == 2
    ext = _exterior_edges(t)

    def on(y):
        return ext[np.all(np.abs(p[ext, 1] - y) < 1e-12, axis=1)]
    material = {"steel": (200e9, 0.3), "brass": (100e9, 0.34)}
    region_of = {"background": "steel", "upper": "brass"}
    names = mesh.region_names
    solids = []
    which = {}
    for k, nodes in enumerate(bodies):
        local = -np.ones(len(p), dtype=int)
        local[nodes] = np.arange(len(nodes))
        tris = np.flatnonzero(np.isin(t[:, 0], nodes))
        regions = {names[int(r)] for r in np.asarray(mesh.regions)[tris]}
        assert len(regions) == 1
        (region,) = regions
        e, nu = material[region_of[region]]
        tags = {}
        for tag, y in (("slave", 3.0e-3), ("master", 2.5e-3)):
            edges = on(y)
            edges = edges[np.all(local[edges] >= 0, axis=1)]
            if len(edges):
                tags[tag] = local[edges]
                which[tag] = k
        fixed = {}
        for y, dy in ((0.0, 0.0), (5.5e-3, -0.502e-3)):
            for i in nodes[np.abs(p[nodes, 1] - y) < 1e-12]:
                fixed[(int(local[i]), 0)] = 0.0
                fixed[(int(local[i]), 1)] = dy
        solids.append((ElasticBody2D(Mesh(p[nodes], local[t[tris]], {}, tags), youngs_modulus=e, poisson_ratio=nu,
                                     prescribed_displacement=fixed), nodes))
    direct = solve_frictionless_contact_2d([b for b, _ in solids], [ContactPair2D(
        (which["slave"], "slave"), (which["master"], "master"))], plane="strain")
    u = np.zeros_like(p)
    for (_b, nodes), d in zip(solids, direct.displacement):
        u[nodes] = d
    assert _rel(result.fields["displacement"], u) <= 1e-12
    assert result.summary()["bodies"] == [["upper"], ["background"]]


def _in_metres(data):
    data = copy.deepcopy(data)
    comp = data["geometry"]["components"]["block"]
    comp["length_unit"] = "m"
    comp["domain"] = {k: v / 1000 for k, v in comp["domain"].items()}
    data["mesh"]["element_size"] = "0.000125 m"
    c = data["physics"]["indent"]["contact"]["top"]["rigid_cylinder"]
    c.update(center=["0 m", "0.05 m"], radius="0.05 m", displacement=["0 m", "-2e-05 m"])
    data["physics"]["indent"]["prescribed_displacement"]["bottom"] = {"x": "0 m", "y": "0 m"}
    return data


def test_i2_the_hertz_example_in_metres_gives_the_same_fields(example1):
    metres = go(_in_metres(load(X1_PATH)))
    a, b = metres.fields, example1.fields
    assert a.keys() == b.keys()
    assert a["node_coordinates"].shape == b["node_coordinates"].shape
    for key in ("node_coordinates", "displacement", "stress", "reaction_force_per_depth", "contact_force_per_depth",
                "contact_pressure"):
        assert _rel(a[key], b[key]) <= 1e-10, key
    assert np.array_equal(a["contact_state"], b["contact_state"])


# ----------------------------------------------------------------------------- L1-L5

@pytest.mark.parametrize("extra", [{"friction_coefficient": 0.3}, {"sliding": "large"},
                                   {"sliding": "large", "friction_coefficient": 0.3}])
def test_l1_a_one_row_load_path_is_the_document_without_one(extra):
    a = go(coarse(**extra))
    b = go(coarse(**extra, load_path={"load_factor": [1.0]}))
    assert fields_sha(a) == fields_sha(b)
    assert engine_sha(a.engine) == engine_sha(b.engine)


def test_l2_a_translation_equal_to_displacement_times_load_factor_is_the_displacement():
    factors = [0.5, 1.0]
    a = go(coarse(sliding="large", load_factors=factors))
    doc = Document.from_dict(coarse())
    base = doc.si["physics"]["indent"]["contact"]["top"]["rigid_cylinder"]["displacement"]
    rows = [[f"{s * float(v)!r} m" for v in base] for s in factors]
    b = go(coarse(sliding="large", contact={"top": {"slave": "top", "rigid_cylinder": {
        "center": ["0 mm", "50 mm"], "radius": "50 mm"}}}, load_path={"load_factor": factors,
                                                                      "translation": {"top": rows}}))
    assert fields_sha(a) == fields_sha(b)
    assert engine_sha(a.engine) == engine_sha(b.engine)


def test_l3_load_factors_is_load_path_load_factor():
    a = go(coarse(friction_coefficient=0.3, load_factors=[0.25, 0.5, 1.0]))
    b = go(coarse(friction_coefficient=0.3, load_path={"load_factor": [0.25, 0.5, 1.0]}))
    assert fields_sha(a) == fields_sha(b)


@pytest.mark.parametrize("sliding, bound", [("small", 1e-10), ("large", 1e-9)])
def test_l4_friction_coefficient_zero_is_the_frictionless_route(sliding, bound):
    a = go(x1(sliding=sliding))
    b = go(x1(sliding=sliding, friction_coefficient=0.0))
    assert a.summary()["route"] != b.summary()["route"]
    fa, fb = a.fields, b.fields                       # the frictional route always saves a table of steps
    path_a = sliding == "large"
    for key in ("displacement", "contact_pressure"):
        assert _rel(last(fb[key], True), last(fa[key], path_a)) <= bound, key
    assert np.array_equal(last(fb["contact_state"], True) > 0, last(fa["contact_state"], path_a) > 0)


def scaled_hertz(sigma, sliding):
    data = x1(sliding=sliding)
    c = data["physics"]["indent"]["contact"]["top"]["rigid_cylinder"]
    radius = 50.0 / sigma
    c.update(center=["0 mm", f"{radius!r} mm"], radius=f"{radius!r} mm", displacement=["0 mm", f"{-0.02 * sigma!r} mm"])
    return data


def l5_measures():
    out = []
    for sigma in (1.0, 0.1, 0.01):
        small, large = go(scaled_hertz(sigma, "small")), go(scaled_hertz(sigma, "large"))
        fs, fl = small.fields, large.fields
        out.append(dict(sigma=sigma, small_active=fs["contact_state"] > 0, large_active=fl["contact_state"][-1] > 0,
                        displacement=_rel(fl["displacement"][-1], fs["displacement"]),
                        pressure=_rel(fl["contact_pressure"][-1], fs["contact_pressure"])))
    return out


@pytest.mark.slow
def test_l5_large_sliding_tends_to_small_sliding_as_the_problem_is_scaled_down():
    rows = l5_measures()
    for r in rows:
        assert np.array_equal(r["small_active"], r["large_active"]), r["sigma"]
        assert np.array_equal(r["small_active"], rows[0]["small_active"]), r["sigma"]
    for key in ("displacement", "pressure"):
        for before, after in zip(rows, rows[1:]):
            assert after[key] <= 1e-9 or before[key] / after[key] >= 5, (key, before[key], after[key])


# ----------------------------------------------------------------------------- R: refusals

def _with_entry(data, **changes):
    data = copy.deepcopy(data)
    entry = next(iter(data["physics"].values()))
    for key, value in changes.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
    return data


def _pair(data, **changes):
    data = copy.deepcopy(data)
    entry = next(iter(data["physics"].values()))
    pair = next(iter(entry["contact"].values()))
    for key, value in changes.items():
        if value is None:
            pair.pop(key, None)
        else:
            pair[key] = value
    return data


P = "physics.indent"
REFUSED_KEYS = [
    ("load_steps", [1.0], f"{kind.CONTACT} takes its steps as the table load_path (or load_factors)"),
    ("element_order", 2, f"{kind.CONTACT} solves on linear triangles; element_order 2 is not taken"),
    ("force", {"top": ["0 N", "1 N"]}, "point loads are not supported; give a traction on a boundary"),
    ("force_per_depth", {"top": ["0 N/m", "1 N/m"]}, "point loads are not supported; give a traction on a boundary"),
    ("supports", {"bottom": "fixed"}, f"{kind.CONTACT} holds bodies by prescribed_displacement (a 2D document has no "
                                      "supports)"),
    ("youngs_modulus", "1 GPa", f"{kind.CONTACT} takes it from materials.<m>"),
    ("poisson_ratio", 0.3, f"{kind.CONTACT} takes it from materials.<m>"),
    ("stress_free_temperature", "293 K", f"{kind.CONTACT} has no heat; it is isothermal"),
    ("thermal_conductivity", "1 W/(m*K)", f"{kind.CONTACT} has no heat; it is isothermal"),
    ("gravitational_acceleration", ["0 m/s^2", "-9.81 m/s^2"], "gravity needs mass_density, which this kind does not "
     "read; give the weight as body_force_density (such as [\"0 N/m^3\", \"-77000 N/m^3\"])"),
    ("yield_stress", "250 MPa", f"{kind.CONTACT} is linear elastic; plasticity is mechanics.plasticity3d"),
]


@pytest.mark.parametrize("key, value, message", REFUSED_KEYS, ids=[r[0] for r in REFUSED_KEYS])
def test_r_refused_keys(key, value, message):
    code, path, text = refusal(_with_entry(x1(), **{key: value}))
    assert (code, path) == ("E-CONTRACT", f"{P}.{key}")
    assert message in text


def test_r_absolute_pressure_and_3d_surfaces():
    code, path, text = refusal(_with_entry(x1(), absolute_pressure={"top": "1 bar"}))
    assert (code, path) == ("E-ABSOLUTE-AS-LOAD", f"{P}.absolute_pressure")
    for shape, message in (("rigid_plane", "a rigid plane is a 3D surface (give rigid_line)"),
                           ("rigid_sphere", "a rigid sphere is a 3D surface (give rigid_cylinder)")):
        code, path, text = refusal(_pair(x1(), **{shape: {"center": ["0 mm", "0 mm", "0 mm"]}}))
        assert (code, path) == ("E-CONTRACT", f"{P}.contact.top.{shape}"), shape
        assert message in text


CONTRACT = [
    ("frictionless small sliding takes no load path",
     lambda: x1(load_path={"load_factor": [0.5, 1.0]}), "E-CONTRACT", f"{P}.load_path",
     f"{P}.load_path: a frictionless small-sliding {kind.CONTACT} is one solve at the given loads; it takes no load "
     "path (give friction_coefficient, or sliding \"large\", for a load path)"),
    ("frictionless small sliding takes no load factors",
     lambda: x1(load_factors=[0.5, 1.0]), "E-CONTRACT", f"{P}.load_factors",
     f"{P}.load_factors: a frictionless small-sliding {kind.CONTACT} is one solve at the given loads; it takes no "
     "load path (give friction_coefficient, or sliding \"large\", for a load path)"),
    ("multipliers without friction",
     lambda: x1(multipliers="dual", sliding="large"), "E-CONTRACT", f"{P}.multipliers",
     f"{P}.multipliers: the multiplier space is chosen for frictional contact; give friction_coefficient or leave "
     "multipliers out"),
    ("load_path and load_factors",
     lambda: x1(sliding="large", load_factors=[1.0], load_path={"load_factor": [1.0]}), "E-CONTRACT",
     f"{P}.load_factors", f"{P}.load_factors: give the load factors once, in load_path.load_factor or as load_factors"),
    ("columns of different lengths",
     lambda: x1(sliding="large", contact={"top": {"slave": "top", "rigid_cylinder": {
         "center": ["0 mm", "50 mm"], "radius": "50 mm"}}},
         load_path={"load_factor": [1.0, 1.0], "translation": {"top": [["0 mm", "-0.01 mm"]]}}),
     "E-CONTRACT", f"{P}.load_path", f"{P}.load_path: every column of the load path has one entry per step; the "
     "lengths are {'load_factor': 2, 'translation.top': 1}"),
    ("a translation and a displacement",
     lambda: x1(sliding="large", load_path={"translation": {"top": [["0 mm", "-0.01 mm"]]}}), "E-CONTRACT",
     f"{P}.load_path.translation.top", f"{P}.load_path.translation.top: pair 'top' also gives "
     "rigid_cylinder.displacement; give the rigid surface's motion once"),
    ("a translation of an unknown pair",
     lambda: x1(sliding="large", load_path={"translation": {"nope": [["0 mm", "-0.01 mm"]]}}),
     "E-SELECTION-UNKNOWN", f"{P}.load_path.translation.nope",
     f"{P}.load_path.translation.nope: no contact pair 'nope'; expected one of ['top']"),
    ("more than 200 steps",
     lambda: x1(sliding="large", load_factors={"values": [1.0] * 201}), "E-DOMAIN", f"{P}.load_factors",
     f"{P}.load_factors: give 1 to 200 steps"),
    ("more than 200 rows",
     lambda: x1(sliding="large", load_path={"load_factor": {"values": [1.0] * 201}}), "E-DOMAIN", f"{P}.load_path",
     f"{P}.load_path: give 1 to 200 steps"),
    ("no contact pair", lambda: x1(contact={}), "E-KEY-MISSING", f"{P}.contact",
     f"{P}.contact: give at least one contact pair"),
    ("more than 16 pairs",
     lambda: x1(contact={f"p{i}": {"slave": "top", "rigid_cylinder": {"center": ["0 mm", "50 mm"],
                                                                     "radius": "50 mm"}} for i in range(17)}),
     "E-DOMAIN", f"{P}.contact", f"{P}.contact: at most 16 contact pairs"),
    ("no master", lambda: _pair(x1(), rigid_cylinder=None), "E-KEY-MISSING", f"{P}.contact.top",
     f"{P}.contact.top: give exactly one of master (a boundary of another body), rigid_line and rigid_cylinder"),
    ("two masters", lambda: _pair(x1(), rigid_line={"point": ["0 mm", "0 mm"], "normal": [0, -1]}), "E-CONTRACT",
     f"{P}.contact.top",
     f"{P}.contact.top: give exactly one of master (a boundary of another body), rigid_line and rigid_cylinder"),
    ("an unknown slave", lambda: _pair(x1(), slave="nope"), "E-SELECTION-UNKNOWN", f"{P}.contact.top.slave",
     f"{P}.contact.top.slave: no side, boundary tag or exterior selection of that name; expected one of "
     "['bottom', 'left', 'outer', 'right', 'top']"),
    ("a slave that carries a traction", lambda: x1(traction={"top": ["0 Pa", "-1 Pa"]}), "E-CONTRACT",
     f"{P}.contact.top.slave", f"{P}.contact.top.slave: 'top' also carries a traction; a contact surface carries no "
                               "other load"),
    ("self contact", lambda: _pair(two(), master="upper_face"), "E-CONTRACT", "physics.pair.contact.face.master",
     "physics.pair.contact.face.master: the master is the slave; self contact is not supported"),
    ("a zero line normal", lambda: _pair(x1(), rigid_cylinder=None, rigid_line={"point": ["0 mm", "0 mm"],
                                                                                "normal": [0, 0]}),
     "E-DOMAIN", f"{P}.contact.top.rigid_line.normal", f"{P}.contact.top.rigid_line.normal: the normal must not be zero"),
    ("a translation of an elastic master",
     lambda: _with_entry(two(), sliding="large", load_path={"translation": {"face": [["0 mm", "0 mm"]]}}),
     "E-CONTRACT", "physics.pair.load_path.translation.face", "physics.pair.load_path.translation.face: pair 'face' "
     "has an elastic master, which moves by its own prescribed displacement; a translation moves a rigid surface"),
]


@pytest.mark.parametrize("what, data, code, path, message", CONTRACT, ids=[r[0] for r in CONTRACT])
def test_r_contract_rules(what, data, code, path, message):
    assert refusal(data()) == (code, path, message)


def _full_width(data):
    """The two blocks with the lid as wide as the base: the side ``left`` lies on both."""
    comp = data["geometry"]["components"]["c"]
    comp["features"] = [f for f in comp["features"] if not f["name"].startswith("air")]
    comp["features"][1].update(x=0.0, w=10.0)
    return data


MESH_LEVEL = [
    ("a rigid surface inside the slave",
     lambda: _pair(x1(), rigid_cylinder={"center": ["0 mm", "49.9 mm"], "radius": "50 mm"}), "E-DOMAIN",
     f"{P}.contact.top.rigid_cylinder", "the rigid surface starts 0.0001 m inside the slave"),
    ("a cylinder centre behind the slave",
     lambda: _pair(x1(), rigid_cylinder={"center": ["0 mm", "-50 mm"], "radius": "50 mm"}), "E-DOMAIN",
     f"{P}.contact.top.rigid_cylinder.center", "the centre lies behind the slave"),
    ("a contact surface on two bodies",
     lambda: _pair(_full_width(two()), slave="left", master=None,
                   rigid_line={"point": ["-1 mm", "0 mm"], "normal": [1, 0]}),
     "E-CONTRACT", "physics.pair.contact.face.slave", "'left' lies on 2 separate bodies; a contact surface lies on one "
                                                     "body"),
]


def test_r_mesh_level_refusals():
    code, path, text = refusal(MESH_LEVEL[0][1](), solve=True)
    assert (code, path) == (MESH_LEVEL[0][2], MESH_LEVEL[0][3]) and MESH_LEVEL[0][4] in text
    code, path, text = refusal(MESH_LEVEL[1][1](), solve=True)
    assert (code, path) == (MESH_LEVEL[1][2], MESH_LEVEL[1][3]) and MESH_LEVEL[1][4] in text
    code, path, text = refusal(MESH_LEVEL[2][1](), solve=True)
    assert (code, path) == (MESH_LEVEL[2][2], MESH_LEVEL[2][3]) and MESH_LEVEL[2][4] in text
    data = two()
    data["physics"]["pair"]["prescribed_displacement"]["top"] = {"y": "-0.502 mm"}
    code, path, text = refusal(data, solve=True)
    assert (code, path) == ("E-CONTRACT", "physics.pair.prescribed_displacement")
    assert "constraints leave a rigid-body motion free in the body made of regions ['upper']" in text


def test_r_engine_refusals_keep_the_engine_reason(monkeypatch):
    # a negative friction coefficient stops at the reader (the quantity's domain), before the engine's own refusal
    code, path, _text = refusal(coarse(friction_coefficient=-0.1))
    assert (code, path) == ("E-DOMAIN", f"{P}.friction_coefficient")
    # a pair and its mirror (slave and master swapped): the engine refuses the redundant constraints, with its reason
    data = two()
    data["physics"]["pair"]["contact"]["mirror"] = {"slave": "lower_face", "master": "upper_face"}
    code, path, text = refusal(data, solve=True)
    doc = Document.from_dict(copy.deepcopy(data))
    doc.validate()
    mesh, rm, _tri = build_region_mesh(handoff_03(doc))
    f, args, kw = kind.solve_inputs(doc.si["physics"]["pair"], kind.contact_inputs(doc, mesh, rm))
    with pytest.raises(ValueError) as engine:
        f(*args, **kw)
    assert (code, path, text) == ("E-CONTRACT", "physics.pair.contact",
                                  f"physics.pair.contact: the contact solve failed: {engine.value} "
                                  "(among the pairs 'face', 'mirror')")

    def stuck(*args, **kwargs):
        raise galerkin.contact2d.ContactConvergenceError("step 1: the active set did not settle in 50 iterations", ())
    monkeypatch.setattr(galerkin.contact2d, "solve_large_sliding_contact_2d", stuck)
    code, path, text = refusal(coarse(sliding="large", load_factors=[0.5, 1.0]), solve=True)
    assert (code, path) == ("E-DOMAIN", f"{P}.contact")
    assert text.startswith(f"{P}.contact: the active set of the contact solve does not settle at step 1 (step 1: the "
                           "active set did not settle in 50 iterations)")

    def bad(*args, **kwargs):
        raise ValueError("an engine reason")
    monkeypatch.setattr(galerkin.contact2d, "solve_frictionless_contact_2d", bad)
    assert refusal(coarse(), solve=True) == ("E-CONTRACT", f"{P}.contact",
                                              f"{P}.contact: the contact solve failed: an engine reason")


# ----------------------------------------------------------------------------- X1, X2, X3

def test_x1_hertz_half_width_and_peak_for_the_measured_force(example1):
    m = x1_measures(example1)
    assert abs(m["span"] - 2 * m["a_P"]) <= 3 * H, m
    assert abs(m["peak_error"]) <= 0.05, m
    assert example1.summary()["warnings"] == []


def test_x2_the_sliding_cylinder_slips_on_the_coulomb_bound_with_the_exact_centroid_and_width(example2):
    rows = x2_measures(example2)
    assert len(rows) == 20 and rows[0]["shift"] == 0.0
    for r in rows[1:]:
        assert r["active"] > 0 and r["slip"] == r["active"], r
        assert r["local_frame"] <= 1e-9, r
        assert r["offset_over_a"] < 0, r
        assert abs(r["offset_over_a"] - r["exact_offset_over_a"]) <= 0.5 * abs(r["exact_offset_over_a"]), r
        assert abs(r["span"] - 2 * r["a_P"]) <= 3 * H, r
    q = np.mean([r["q_over_p_minus_mu"] for r in rows[1:]])
    excess = np.mean([r["excess_over_a"] for r in rows[1:]])
    assert abs(q / X2_Q_OVER_P_MINUS_MU - 1) <= 0.10, q          # regression, measured with this engine
    assert abs(excess / X2_CENTROID_EXCESS_OVER_A - 1) <= 0.10, excess
    s = example2.summary()
    assert all(step["geometry_iterations"] >= 1 for step in s["steps"])


def test_x3_two_elastic_bodies_along_a_load_path_equal_the_frictional_solver():
    factors = [0.25, 0.5, 1.0, 0.5]
    data = two(mu=0.3, factors={"values": factors}, dy_top="-0.5005 mm")
    result = go(data)
    doc = Document.from_dict(copy.deepcopy(data))
    mesh, _rm, _tri = build_region_mesh(handoff_03(doc))
    p, t = np.asarray(mesh.nodes), np.asarray(mesh.triangles)
    bodies = _components(t, len(p))
    material = {"background": (200e9, 0.3), "upper": (100e9, 0.34)}
    names = mesh.region_names
    meshes, held = [], []
    which = {}
    dy = doc.si["physics"]["pair"]["prescribed_displacement"]["top"]["y"]
    for k, nodes in enumerate(bodies):
        local = -np.ones(len(p), dtype=int)
        local[nodes] = np.arange(len(nodes))
        tris = np.flatnonzero(np.isin(t[:, 0], nodes))
        tags = {}
        for role, tag in (("slave", "upper_face"), ("master", "lower_face")):
            e = np.asarray(mesh.boundary_edges[tag])
            if np.all(local[e] >= 0):
                tags[f"contact:face:{role}"] = local[e]
                which[role] = k
        meshes.append((Mesh(p[nodes], local[t[tris]], {}, tags, regions=np.asarray(mesh.regions)[tris],
                            region_names=list(names)), nodes, local))
        fixed = {}
        for side, (vx, vy) in (("bottom", (0.0, 0.0)), ("top", (0.0, dy))):
            for i in np.asarray(mesh.boundary[side]):
                if local[i] >= 0:
                    fixed[(int(local[i]), 0)], fixed[(int(local[i]), 1)] = vx, vy
        held.append(dict(sorted(fixed.items())))
    e = {r: material[r][0] for r in material}
    nu = {r: material[r][1] for r in material}
    steps = [ContactLoadStep2D(bodies=[ElasticBody2D(m, youngs_modulus=e, poisson_ratio=nu,
                                                     prescribed_displacement={k: s * v for k, v in fx.items()})
                                       for (m, _n, _l), fx in zip(meshes, held)],
                               contact_pairs=[ContactPair2D((which["slave"], "contact:face:slave"),
                                                            (which["master"], "contact:face:master"))])
             for s in factors]
    direct = solve_frictional_contact_2d(steps, plane="strain", friction_coefficient=[0.3])
    assert engine_sha(direct) == engine_sha(result.engine)
    s = result.summary()
    assert [st["load_factor"]["value"] for st in s["steps"]] == factors
    assert s["contact"]["face"]["master_body"] == which["master"]


# ----------------------------------------------------------------------------- C, D, E

def _spacing(radius, h):
    count = int(math.ceil((2 * math.pi / 3) * radius / (0.25 * h))) + 1
    return 2 * radius * math.sin((2 * math.pi / 3) / (count - 1) / 2)


def c_measures():
    out = {"hertz": None, "rigid": {}, "elastic": {}}
    spacing = _spacing(0.05, H)
    for k in (0.5, 2.0):
        r = go(x1(contact={"top": {"slave": "top", "rigid_cylinder": {
            "center": ["0 mm", "50 mm"], "radius": "50 mm",
            "displacement": [f"{k * spacing!r} m", "-0.02 mm"]}}}))
        out["rigid"][k] = r.summary()
    base = two()
    doc = Document.from_dict(copy.deepcopy(base))
    mesh, _rm, _tri = build_region_mesh(handoff_03(doc))
    e = np.asarray(mesh.boundary_edges["lower_face"])
    lengths = np.linalg.norm(np.diff(np.asarray(mesh.nodes)[e], axis=1)[:, 0], axis=1)
    out["master_edge"] = (float(lengths.min()), float(lengths.max()))
    for k, edge in ((0.5, lengths.max()), (2.0, lengths.min())):
        out["elastic"][k] = go(two(dx_bottom=f"{float(k * edge)!r} m")).summary()
    return out


def test_c_the_small_sliding_warning_on_both_sides_of_its_limit(example1):
    s = example1.summary()
    assert s["warnings"] == [] and s["contact"]["top"]["maximum_tangential_motion_over_master_edge"] < 1
    m = c_measures()
    for group in ("rigid", "elastic"):
        below, above = m[group][0.5], m[group][2.0]
        (pair,) = below["contact"]
        assert below["warnings"] == [], group
        assert below["contact"][pair]["maximum_tangential_motion_over_master_edge"] <= 1, group
        assert above["contact"][pair]["maximum_tangential_motion_over_master_edge"] > 1, group
        (w,) = above["warnings"]
        assert w["code"] == kind.LARGE_SLIDING_WARNING and w["path"].endswith(f".contact.{pair}")
        assert w["message"].startswith(f"contact.{pair}: slave node ")
        assert "small sliding pairs the surfaces once, in the reference configuration; use sliding: \"large\"" \
            in w["message"]


def test_a_patch_the_mesh_misses_is_refused_and_a_coarse_one_reported():
    """The Hertz example 5 um deep, the cylinder midway between two nodes: 0 N/m at 2 mm, 2884 N/m on a fine mesh."""
    def at(size):
        cylinder = {"center": [f"{size / 2} mm", "50 mm"], "radius": "50 mm", "displacement": ["0 mm", "-0.005 mm"]}
        data = x1(contact={"top": {"slave": "top", "rigid_cylinder": cylinder}})
        data["mesh"]["element_size"] = f"{size} mm"
        return data
    with pytest.raises(DocumentError) as refused:
        go(at(2))
    assert (refused.value.code, refused.value.path) == ("E-DOMAIN", "physics.indent.contact.top")
    assert "contact force is 0 N" in str(refused.value)
    for size, code, start in ((1, "W-CONTACT-MISSED", "part of the contact is missed: with 2 active"),
                              (.5, "W-CONTACT-COARSE", "the contact patch is fewer than 3 slave nodes across")):
        (w,) = go(at(size)).summary()["warnings"]
        assert (w["code"], w["path"]) == (code, "physics.indent.contact.top")
        assert w["message"].startswith(f"contact.top: {start}")


def corner(delta, depth_mm=0.2):
    """The Hertz block and a rigid cylinder placed beyond its right corner so that the circle passes through the corner
    at distance ``delta`` from the axis, then moved ``depth_mm`` down (small sliding, frictionless). The nodes left of
    the corner pair toward the end of the arc, which lies at R sin 60 degrees from the axis."""
    radius = 0.05
    x0, y0 = 0.008 + delta, math.sqrt(radius ** 2 - delta ** 2)
    return x1(contact={"top": {"slave": "top", "rigid_cylinder": {
        "center": [f"{x0!r} m", f"{y0!r} m"], "radius": "50 mm", "displacement": ["0 m", f"{-depth_mm * 1e-3!r} m"]}}})


def d_measures():
    end = 0.05 * math.sin(math.pi / 3)
    out = {}
    for label, off in (("3a", 3 * A), ("a", A), ("h/20", 0.05 * H)):
        try:
            s = go(corner(end - off)).summary()
            out[label] = ("runs", s["steps"][-1]["contact"]["top"]["active_nodes"],
                          s["steps"][-1]["contact"]["top"]["unpaired_slave_nodes"])
        except DocumentError as err:
            out[label] = ("refused", err.code, str(err))
    return out


def test_d_a_contact_that_reaches_the_end_of_the_arc_is_refused():
    end = 0.05 * math.sin(math.pi / 3)
    runs = go(corner(end - 3 * A)).summary()["steps"][-1]["contact"]["top"]
    assert runs["active_nodes"] >= 1 and runs["unpaired_slave_nodes"] > 0
    code, path, text = refusal(corner(end - 0.05 * H), solve=True)
    assert (code, path) == ("E-DOMAIN", f"{P}.contact.top")
    assert text.startswith(f"{P}.contact.top: the contact reaches the end of the rigid surface at step 0 (slave node ")
    assert text.endswith("the rigid cylinder covers +-60 degrees about the slave's normal")


def test_d_an_elastic_master_shorter_than_its_slave_reports_the_unpaired_slave_nodes():
    data = two(slave="lower_face", master="upper_face", dy_top="-0.5002 mm")
    result = go(data)
    s = result.summary()
    block = s["steps"][-1]["contact"]["face"]
    doc = Document.from_dict(copy.deepcopy(data))
    mesh, _rm, _tri = build_region_mesh(handoff_03(doc))
    p = np.asarray(mesh.nodes)
    edges = np.asarray(mesh.boundary_edges["lower_face"])
    paired = set()
    for a, b in edges.tolist():
        lo, hi = sorted((p[a, 0], p[b, 0]))
        if min(hi, 0.008) - max(lo, 0.002) > 1e-12:          # the edge meets the master's projection
            paired |= {a, b}
    expected = len(np.unique(edges)) - len(paired)
    assert expected > 0
    assert block["unpaired_slave_nodes"] == expected
    f = result.fields
    assert int(np.count_nonzero(f["contact_paired"] == 0)) == expected


def test_e_depth_totals_are_the_per_depth_values_times_the_depth():
    plain = go(coarse())
    data = coarse()
    data["geometry"]["components"]["block"]["depth"] = "2 mm"
    deep = go(data)
    assert fields_sha(plain) == fields_sha(deep)
    a, b = plain.summary(), deep.summary()
    block = b["steps"][-1]["contact"]["top"]
    per_depth = a["steps"][-1]["contact"]["top"]["force_per_depth"]["values"]
    assert block["force"]["unit"] == "N" and block["force"]["values"] == [v * 0.002 for v in per_depth]
    for key in ("reaction_force", "applied_force"):
        assert b["balance"][key]["values"] == [v * 0.002 for v in a["balance"][f"{key}_per_depth"]["values"]], key
    assert "force" not in a["steps"][-1]["contact"]["top"]


# ----------------------------------------------------------------------------- S: saved results and the CLI

def _cli(*args):
    from simcase.cli import main
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
        code = main([*map(str, args)])
    return code, out.getvalue()


#: explain --json rows of the examples: (count, SHA-256 of the rows, keys sorted)
EXPLAIN_ROWS = {"contact_cylinder_on_block.json": (23, "1987a4f31ef820f421c93bb2906bf60a59b5dc7bd4e0ba30095be60306afaaf5"),
                "sliding_cylinder_on_block.json": (44, "3264deaaf0c3cbb30a450d87fc6d69b74f0f1a81fed24620621ea6e9adf5cc1d")}


def _explain_digest(path):
    code, out = _cli("explain", "--json", path)
    rows = json.loads(out)
    digest = hashlib.sha256(json.dumps(rows, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
                            .encode("utf-8")).hexdigest()
    return code, len(rows), digest


@pytest.mark.parametrize("name", sorted(EXPLAIN_ROWS))
def test_s_validate_explain_and_fix_the_examples(name, tmp_path):
    path = EXAMPLES / name
    assert _cli("validate", path)[0] == 0
    code, count, digest = _explain_digest(path)
    assert code == 0 and (count, digest) == EXPLAIN_ROWS[name]
    copy_path = tmp_path / name
    copy_path.write_text(path.read_text(encoding="utf-8"), encoding="utf-8")
    assert _cli("fix", "--in-place", copy_path)[0] == 0
    assert json.loads(copy_path.read_text(encoding="utf-8")) == load(path)


def _read_back(folder):
    folder = Path(folder)
    summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    with np.load(folder / "fields.npz", allow_pickle=False) as z:
        arrays = {k: z[k] for k in z.files}
    return summary, arrays


@pytest.mark.parametrize("which", ["example1", "example2"])
def test_s_the_cli_run_saves_what_the_run_returns(which, request, tmp_path):
    result = request.getfixturevalue(which)
    path = X1_PATH if which == "example1" else X2_PATH
    out = tmp_path / "out"
    assert _cli("run", "-q", "-o", out, path)[0] == 0
    summary, arrays = _read_back(out)
    fields = result.fields
    for key, value in fields.items():
        assert _sha(arrays[key]) == _sha(value), key
    own = Path(result.save(tmp_path / "own"))
    s2, a2 = _read_back(own)
    assert {k: _sha(v) for k, v in a2.items() if k in fields} == {k: _sha(v) for k, v in fields.items()}
    mine = json.loads(json.dumps(result.summary(), default=float))
    for key in ("timing", "software_versions"):
        mine.pop(key), summary.pop(key), s2.pop(key)
    assert summary == mine and s2 == mine
    assert str(arrays["result_format"]) == mine["result_format"]
    assert str(arrays["field_layout"]) == mine["field_layout"]


def test_s_solve_contact2d_on_the_region_mesh_is_the_run(example1):
    data = load(X1_PATH)
    doc = Document.from_dict(copy.deepcopy(data))
    mesh, rm, _tri = build_region_mesh(handoff_03(doc))
    again = solve_contact2d(data, mesh, rm, verbose=False)
    assert fields_sha(again) == fields_sha(example1)
    other = copy.deepcopy(data)
    other["physics"]["indent"] = {"type": "mechanics.elasticity2d", "plane": "strain",
                                  "prescribed_displacement": {"bottom": {"x": "0 mm", "y": "0 mm"}}}
    code, path, text = _refusal(lambda: solve_contact2d(other, mesh, rm, verbose=False))
    assert code == "E-CONTRACT" and "solve_contact2d takes a mechanics.contact2d document" in text


def test_r_a_contact_surface_given_twice_with_the_same_partner():
    """A second contact entry on the same side with the same partner changed the pairing of the first (other
    contact nodes and pair indices) without a word; it is refused, naming both pairs. (The mirrored pair, slave
    and master swapped, is refused by galerkin as redundant.)"""
    data = two()
    data["physics"]["pair"]["contact"]["again"] = {"slave": "upper_face", "master": "lower_face"}
    code, path, message = refusal(data, solve=True)
    assert path.endswith("contact.again.slave") and "'face'" in message and "once" in message, (code, path, message)


def test_r_two_rigid_surfaces_on_one_slave_are_refused():
    data = coarse()
    contact = data["physics"]["indent"]["contact"]
    contact["flat"] = {"slave": "top", "rigid_line": {"point": ["0 mm", "1 mm"], "normal": [0, -1]}}
    code, path, message = refusal(data, solve=True)
    assert path.endswith("contact.flat.slave") and "'top'" in message, (code, path, message)
    assert "two rollers" in message and "one named piece of the face for each" in message


def test_a_rigid_line_pressing_a_flat_face_is_solved():
    """A block's flat bottom on a rigid line: its end nodes lie on the joint of the line's end segments, where the
    nearest segment is either, and the run was always refused ("the contact reaches the end of the rigid surface").
    Only a node beyond the polyline's actual ends is refused. Left side held in x: the exact uniform state, force
    per depth E/(1 - nu^2) * (0.004 / 4) * 10 mm."""
    phys = {"type": "mechanics.contact2d", "plane": "strain",
            "prescribed_displacement": {"top": {"y": "-0.004 mm"}, "left": {"x": "0 mm"}},
            "contact": {"floor": {"slave": "bottom", "rigid_line": {"point": ["0 mm", "0 mm"], "normal": [0, 1]}}}}
    data = {"openphysics": "0.3", "name": "block on a line",
            "geometry": {"version": 1, "components": {"block": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": 0.0, "xmax": 10.0, "ymin": 0.0, "ymax": 4.0},
                "background": {"material": "steel"}, "features": [], "finalize": "later_wins", "boundary_tags": []}}},
            "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}},
            "mesh": {"element_size": "1 mm"}, "physics": {"press": phys}}
    result = go(data)
    force = result.engine.contact[0].contact_force_per_depth
    exact = 200e9 / (1 - 0.3 ** 2) * (0.004 / 4) * 10e-3
    assert abs(force[1] / exact - 1) <= 1e-9 and abs(force[0]) <= 1e-9 * exact, (force, exact)


def test_a_half_model_with_friction_on_its_symmetry_plane_is_solved():
    """The Hertz example with mu = 0.3 as a half model (symmetry plane u_x = 0): the start set's system is singular
    (a slave node held tangentially by the symmetry condition), not the converged one, and the run was refused as
    redundant. A singular intermediate set now takes a least-squares step; twice the half's normal force is the full
    model's to 1e-3 (the meshes differ)."""
    full = x1(friction_coefficient=0.3)
    half = copy.deepcopy(full)
    half["geometry"]["components"]["block"]["domain"]["xmin"] = 0.0
    half["physics"]["indent"]["prescribed_displacement"]["left"] = {"x": "0 mm"}
    f_full = go(full).engine.steps[-1].contact[0].contact_force_per_depth
    f_half = go(half).engine.steps[-1].contact[0].contact_force_per_depth
    assert abs(2 * f_half[1] / f_full[1] - 1) <= 1e-3, (f_half, f_full)


def test_c_a_pair_with_no_paired_slave_node_warns():
    """A master that never faces the slave (the lower block's bottom as the master of the upper block's bottom) gave
    F = 0 as a solved run without a word: the summary now carries W-CONTACT-NO-PAIRED for that pair."""
    s = go(two(master="bottom")).summary()
    (w,) = [w for w in s["warnings"] if w["code"] == kind.NO_PAIRED_WARNING]
    assert w["path"].endswith(".contact.face") and "no slave node is paired" in w["message"]
    assert s["steps"][-1]["contact"]["face"]["unpaired_slave_nodes"] > 0
    assert go(two()).summary()["warnings"] == []


def test_r_a_rigid_line_perpendicular_to_the_slave_is_refused():
    """A rigid line perpendicular to a straight slave (beside the block, facing its end) has a zero-length middle
    segment: galerkin's raw ValueError "RigidSurface2D nodes must not repeat consecutively" escaped the run."""
    data = coarse()
    data["physics"]["indent"]["contact"] = {
        "top": {"slave": "top", "rigid_line": {"point": ["9 mm", "0 mm"], "normal": [-1, 0]}}}
    code, path, message = refusal(data, solve=True)
    assert (code, path) == ("E-DOMAIN", f"{P}.contact.top.rigid_line.normal") and "perpendicular" in message


def half_disk(sides):
    """A steel half disk (R 4 mm, its flat top pushed 0.05 mm) on a rigid line: the curved slave is the arc, drawn
    from a circle of the given number of sides."""
    phys = {"type": "mechanics.contact2d", "plane": "strain",
            "prescribed_displacement": {"top": {"x": "0 mm", "y": "-0.05 mm"}},
            "contact": {"arc": {"slave": "arc", "rigid_line": {"point": ["0 mm", "0 mm"], "normal": [0, 1]}}}}
    return {"openphysics": "0.3", "name": "half disk",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": -4.0, "xmax": 4.0, "ymin": 0.0, "ymax": 4.0},
                "background": {"material": "steel"},
                "features": [{"name": "air", "type": "rect", "x": -5.0, "y": -1.0, "w": 10.0, "h": 6.0, "material": None},
                             {"name": "disk", "type": "circle", "cx": 0.0, "cy": 4.0, "r": 4.0, "material": "steel"}],
                "finalize": "later_wins",
                "boundary_tags": [{"tag": "arc", "select": {"boundary": {"between": ["disk", "air"]}}}]}}},
            "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}},
            "mesh": {"element_size": "0.1 mm", "controls": [{"select": "disk", "circle_segment_count": sides}]},
            "physics": {"pair": phys}}


def test_c_a_curved_slave_with_facets_long_against_the_contact_width_warns():
    """A round elastic body whose circle has few sides: the pressure follows the straight facets (32 sides: the peak
    3.3 times that of 1024 sides) without a word. W-CONTACT-CIRCLE-SIDES when a straight run of the curved slave in
    the contact zone is longer than a quarter of the contact width; none with 1024 sides; none on a flat slave."""
    coarse_run, fine_run = go(half_disk(32)), go(half_disk(1024))
    (w,) = [w for w in coarse_run.summary()["warnings"] if w["code"] == kind.FACET_WARNING]
    assert w["path"].endswith(".contact.arc") and "circle_segment_count" in w["message"]
    assert fine_run.summary()["warnings"] == []
    peak = [float(r.engine.contact[0].contact_pressure.max()) for r in (coarse_run, fine_run)]
    assert peak[0] > 2 * peak[1], peak


def test_c_the_run_warnings_are_diagnostics_refused_by_strict_unless_accepted(tmp_path):
    """W-CONTACT-NO-PAIRED (and the other contact2d run warnings) are registered codes and document diagnostics:
    --strict exits 3 on them, accept with a reason acknowledges them and the strict run exits 0."""
    from simcase.cli import main
    plain = two(master="bottom")
    accepted = copy.deepcopy(plain)
    accepted["physics"]["pair"]["accept"] = {"W-CONTACT-NO-PAIRED": "the pair is a placeholder"}
    found = [d for d in go(accepted).doc.diagnostics if d.severity == "warning"]
    assert [d.code for d in found] == [kind.NO_PAIRED_WARNING] and found[0].acknowledged == "the pair is a placeholder"
    for label, data, want in (("plain", plain, 3), ("accepted", accepted, 0)):
        doc = tmp_path / f"{label}.json"
        doc.write_text(json.dumps(data), encoding="utf-8")
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            got = main(["run", "--strict", str(doc), "--out", str(tmp_path / f"{label}_out")])
        assert got == want, label


def test_r_the_master_behind_refusal_names_its_pair():
    """The engine numbers the pairs; the document's refusal names the pair, at physics.<name>.contact.<pair>. A floor
    under the lower block (its bottom as the master of the lower block's top) lies behind the slave."""
    data = two()
    comp = data["geometry"]["components"]["c"]
    comp["domain"]["ymin"] = -3.0
    comp["features"] += [{"name": "gap2", "type": "rect", "x": -1.0, "y": -1.0, "w": 12.0, "h": 1.0, "material": None},
                         {"name": "floor", "type": "rect", "x": -1.0, "y": -3.0, "w": 12.0, "h": 2.0, "material": "steel"}]
    comp["boundary_tags"].append({"tag": "lower_bottom", "select": {"boundary": {"between": ["background", "gap2"]}}})
    phys = data["physics"]["pair"]
    phys["prescribed_displacement"]["lower_bottom"] = {"x": "0 mm", "y": "0 mm"}
    phys["contact"] = {"face": phys["contact"]["face"], "under": {"slave": "lower_face", "master": "bottom"}}
    code, path, message = refusal(data, solve=True)
    assert path == "physics.pair.contact.under" and "contact pair 'under'" in message, (code, path, message)
    assert "behind the slave" in message
