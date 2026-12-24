# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``fsi.steady3d``: 3D steady fluid–structure documents (simcase.fsi3d).

Registered before the implementation (registration and amendment 1), never loosened:

- K1: the examples and the variants below against hand-written engine calls on the test's own copy of the mesh (its
  own relabelling, corner split and boundary values, typed in SI): every array and history identical bytes.
- K2 (slow): Richter's plate in a half duct as a document of L1 size (element size 0.08 m, plate 0.05 m: 25,503 flow
  unknowns), "direct", against the engine's own L1 result on its structured mesh (u_x(A) 5.7754e-5 m, drag
  1.36275 N on the half plate): each within 5 %. Not reachable from a document as a whole: the benchmark's inflow
  is bi-parabolic and a document's prescribed velocity is constant, so the test builds the document's mesh,
  arguments and outputs with the kind and hands the engine the bi-parabola on x0.
- K3: (a) a solid cube under a fluid layer pressed by a traction, written entirely as a document (extrude route):
  every solid interface vertex's u_z within 1e-6 relative of the closed form at nu 0.3 and 0.49; (b) the interface
  balance F1 <= 1e-13, F2 <= 1e-9, F3 <= 1e-10, F4 <= 1e-8 on the examples (and on K2's state, slow), and the
  kind's convective integral equal to the test's own (a 3 x 3 x 3 collapsed Gauss rule) within 1e-12 relative.
- K4: every refusal, with its code and path, the engine replaced by a stub that fails.
- K5: units: the layer example in mm, MPa, g/cm^3 and mPa s gives the same bytes as in SI.
- K7: the diagnostics carried through: each present exactly when its condition holds; the stability notice exactly
  once in every result.
- K8: a name on both sides (the plate example's y0 and z1): each side's engine receives that side's faces only; the
  clamp nodes do not move, the fluid's P2 nodes on y0 have zero velocity, and u_z is zero on z1 for both media.
- K9: the size limits refused before the solve; the estimates within a factor 3 of the measured cost on runs longer
  than 60 s (slow, on K2).
- K10: progress files: a failed run leaves status "failed" and the coupling history, and no result; a saved run
  removes the progress folder; with load_steps 3 a killed run leaves its flushed lines and checkpoints.
- K11: the probe evaluator reproduces a quadratic field within 1e-12; a probe outside the solid is refused.
- G: determinism, twice in a process and in a fresh process.

Iteration counts and residual histories are reported, never asserted.
"""

import copy
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.fsi3d as engine  # noqa: E402
from galerkin.fsi import FsiConvergenceError  # noqa: E402
from galerkin.hyperelasticity3d import MooneyRivlin, StVenantKirchhoff  # noqa: E402
from galerkin.mesh3d import Mesh3D, OUTWARD_FACES  # noqa: E402
from galerkin.quadratic_mesh3d import QuadraticMesh3D, TET10_EDGES  # noqa: E402
from simcase import Document, DocumentError, fsi3d, run  # noqa: E402
from simcase import thermal3d as t3  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def solved(data, **kw):
    return run(Document.from_dict(data), verbose=False, **kw)


def plate(**physics):
    data = example("fsi3d_plate_steady")
    data["physics"]["fsi"].update(physics)
    return data


def layer(nu=0.3, **physics):
    data = example("fsi3d_layer_pressure")
    data["materials"]["rubber"]["poisson_ratio"] = nu
    data["physics"]["fsi"].update(physics)
    return data


def without(data, *path):
    data = copy.deepcopy(data)
    node = data
    for key in path[:-1]:
        node = node[key]
    del node[path[-1]]
    return data


# ----------------------------------------------------------------------------- the test's own mesh and values

def own_mesh(data, solid_names, velocity_tags):
    """The document's mesh (simcase's mesher, the route the kind meshes on), relabelled fluid 0 / solid 1 and split at
    the fluid corners, written here."""
    doc = Document.from_dict(data)
    doc.validate()
    mesh, _route, _built = t3.build(doc)
    names = list(mesh.region_names)
    regions = np.isin(np.asarray(mesh.regions), [names.index(n) for n in solid_names]).astype(int)
    nodes, tets = np.asarray(mesh.nodes, float), np.asarray(mesh.tets, np.int64)
    held = np.zeros(len(nodes), bool)
    for tag in velocity_tags:
        held[np.asarray(mesh.tagged_faces[tag]).ravel()] = True
    in_fluid = np.zeros(len(nodes), bool)
    in_fluid[tets[regions == 0].ravel()] = True
    in_solid = np.zeros(len(nodes), bool)
    in_solid[tets[regions == 1].ravel()] = True
    held |= in_fluid & in_solid
    corner = [i for i in range(len(tets)) if regions[i] == 0 and held[tets[i]].all()]
    keep = [i for i in range(len(tets)) if i not in set(corner)]
    new_nodes, new_tets = list(nodes), [tets[i] for i in keep]
    new_regions = [regions[i] for i in keep]
    for k, i in enumerate(corner):
        c = len(nodes) + k
        new_nodes.append(nodes[tets[i]].sum(axis=0) / 4.0)
        for j in range(4):
            t = tets[i].copy()
            t[j] = c
            new_tets.append(t)
            new_regions.append(0)
    return Mesh3D(np.array(new_nodes), np.array(new_tets, dtype=np.int64), regions=np.array(new_regions),
                  region_names=["fluid", "solid"],
                  tagged_faces={k: np.array(v, copy=True) for k, v in mesh.tagged_faces.items()})


def shared_override(mesh, walls, later, value):
    """A callback for ``later`` (the inlet, written after the walls) that is zero at the P2 points it shares with the
    walls written before it, and ``value`` elsewhere."""
    fluid, _m = engine.region_submesh_3d(mesh, "fluid")
    q = QuadraticMesh3D(fluid)

    def points(tag):
        return {tuple(x) for x in q.nodes[np.unique(np.asarray(q.tagged_faces[tag]))].tolist()}
    shared = set().union(*(points(w) for w in walls)) & points(later)

    def velocity(pts):
        pts = np.asarray(pts, float).reshape(-1, 3)
        out = np.empty((len(pts), 3))
        out[...] = value
        for i, x in enumerate(pts.tolist()):
            if tuple(x) in shared:
                out[i] = 0.0
        return out
    return velocity


def hand_plate(mesh, inflow=0.0889, **more):
    """The plate example's engine call written by hand, in SI."""
    u = (inflow, 0.0, 0.0)
    velocity = {"x0": shared_override(mesh, ("y0", "y1", "z0"), "x0", u)}    # by tag, as the kind hands them on
    velocity.update({wall: (0.0, 0.0, 0.0) for wall in ("y0", "y1", "z0")})
    velocity["z1"] = (None, None, 0.0)
    return engine.solve_fsi_steady_3d(
        mesh, mass_density=1000.0, dynamic_viscosity=1.0, prescribed_velocity=velocity, youngs_modulus=1.4e6,
        poisson_ratio=0.4, prescribed_displacement={"y0": (0.0, 0.0, 0.0), "z1": (None, None, 0.0)},
        model=StVenantKirchhoff(), **more)


def hand_layer(mesh, nu=0.3, model=None, **more):
    sides = {"left": (0.0, None, None), "right": (0.0, None, None), "bottom": (None, 0.0, None),
             "top": (None, 0.0, None)}
    return engine.solve_fsi_steady_3d(
        mesh, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=dict(sorted(sides.items())), youngs_modulus=1e6,
        poisson_ratio=nu, prescribed_displacement={"z0": (None, None, 0.0), **sides},
        model=StVenantKirchhoff() if model is None else model, traction={"z1": (0.0, 0.0, -1000.0)}, **more)


def own_p2_value(q, values, point):
    """A P2 field at a reference point, written here: the tetrahedron whose barycentric coordinates of the point are
    all >= -1e-12, then the ten shape functions (vertices, then the edges 01, 12, 20, 03, 13, 23)."""
    x = np.asarray(q.nodes, float)
    for t in np.asarray(q.tets):
        a, b, c, d = x[t[:4]]
        lam123 = np.linalg.solve(np.column_stack([b - a, c - a, d - a]), np.asarray(point, float) - a)
        lam = np.concatenate([[1 - lam123.sum()], lam123])
        if np.all(lam >= -1e-12):
            edges = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
            n = [l * (2 * l - 1) for l in lam] + [4 * lam[i] * lam[j] for i, j in edges]
            return np.asarray(n) @ np.asarray(values, float)[t]
    raise AssertionError("the point is outside the mesh")


def engine_arrays(s):
    return {"velocity": s.flow.velocity, "pressure": s.flow.pressure, "position": s.flow.mesh.nodes,
            "displacement": s.solid.displacement, "interface_force": s.interface_force,
            "fluid_interface_force": s.fluid_interface_force, "interface_nodes": s.interface_nodes,
            "fluid_interface_nodes": s.fluid_interface_nodes,
            "history": np.asarray([c for h in s.load_step_histories for c in h])}


def same_bytes(result, hand):
    a, b = engine_arrays(result.solved), engine_arrays(hand)
    for name in a:
        x, y = np.asarray(a[name]), np.asarray(b[name])
        assert x.shape == y.shape and x.tobytes() == y.tobytes(), name


# ----------------------------------------------------------------------------- K1

@pytest.fixture(scope="module")
def plate_result():
    return solved(plate())


@pytest.fixture(scope="module")
def layer_result():
    return solved(layer())


@pytest.mark.slow
def test_k1_plate_example_matches_the_engine(plate_result):
    mesh = own_mesh(plate(), ["plate"], ["y0", "y1", "z0", "x0"])
    hand = hand_plate(mesh)
    same_bytes(plate_result, hand)
    a = own_p2_value(hand.solid_mesh, hand.solid.displacement, (0.45, 0.15, -0.15))
    assert np.max(np.abs(plate_result.probes["A"] - a)) <= 1e-12 * np.max(np.abs(a))
    held = {wall: (0.0, 0.0, 0.0) for wall in ("x0", "y0", "y1", "z0")}     # the engine's definition: B's masks
    held.update(z1=(None, None, 0.0), interface=(0.0, 0.0, 0.0))
    f = engine.fluid_boundary_force_3d(hand.flow, ["interface"], mass_density=1000.0, dynamic_viscosity=1.0,
                                       prescribed_velocity=held, traction={})
    assert plate_result.forces["plate"].tobytes() == np.asarray(f).tobytes()
    print("K1 plate: probe A", a, "drag", f[0], "iterations", [len(h) for h in hand.load_step_histories])


@pytest.mark.parametrize("case", ["svk", "mooney_rivlin"])
def test_k1_layer_variants_match_the_engine(case, layer_result):
    if case == "svk":
        result, model = layer_result, None
    else:
        result = solved(layer(model={"type": "mooney_rivlin", "c01_fraction": 0.2}))
        model = MooneyRivlin(c01_fraction=0.2)
    mesh = own_mesh(layer(), ["block"], [])
    same_bytes(result, hand_layer(mesh, model=model))


@pytest.mark.slow
def test_k1_plate_with_gmres_two_load_steps_and_aitken_matches_the_engine():
    more = {"solver": "gmres", "load_steps": 2, "coupling": "aitken"}
    result = solved(plate(**more))
    mesh = own_mesh(plate(), ["plate"], ["y0", "y1", "z0", "x0"])
    same_bytes(result, hand_plate(mesh, **more))
    assert codes(result).count("W-FSI3D-STRETCHED-CELLS") == 1 and result.meshed.edge_ratio > 4
    print("K1 gmres: iterations", [len(h) for h in result.solved.load_step_histories])


def test_k1_gmres_on_a_fluid_at_rest_matches_the_engine_and_the_closed_form(record_property):
    """The layer example, a fluid at rest, with "gmres": identical bytes against the hand-written engine call, and
    every interface vertex's u_z within 1e-6 of K3 (a)'s closed form. This test pinned the refusal before (E-DOMAIN:
    Newton stagnated at a normalized residual of 1.96e-2): the flow solver measured continuity against |B| |u| alone,
    which at rest is only the iterative solve's error, so it could not fall; it now includes the momentum's velocity
    scale (galerkin._navier_stokes3d_common.System.residual)."""
    result = solved(layer(solver="gmres"))
    same_bytes(result, hand_layer(own_mesh(layer(), ["block"], []), solver="gmres"))
    s = result.solved
    a = closed_form(0.3)
    nodes, u = np.asarray(s.solid_mesh.nodes), np.asarray(s.solid.displacement)
    iface = np.asarray(s.interface_nodes)
    verts = iface[iface < s.solid_mesh.linear_mesh.num_nodes]
    error = float(np.max(np.abs(u[verts, 2] - (a - 1) * nodes[verts, 2])) / abs(a - 1))
    record_property("relative_error", error)
    assert error <= 1e-6, error


def test_k1_the_engine_defaults_are_recorded(layer_result):
    assert layer_result.engine_options() == {"coupling": "iqn-ils", "relative_tolerance": 1e-8, "iteration_limit": 50,
                                             "mesh_stiffness": "volume", "solver": "direct",
                                             "schur_complement": None, "load_steps": 1}


# ----------------------------------------------------------------------------- K3

def closed_form(nu, E=1e6, p=1e3):
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    a = 1.0
    for _ in range(60):
        a -= (a * (lam + 2 * mu) * (a * a - 1) / 2 + p) / ((lam + 2 * mu) * (3 * a * a - 1) / 2)
    return a


@pytest.mark.parametrize("nu", [0.3, 0.49])
def test_k3_a_pressure_on_a_cube_has_the_closed_form(nu, layer_result, record_property):
    r = layer_result if nu == 0.3 else solved(layer(nu))
    s = r.solved
    a = closed_form(nu)
    nodes, u = np.asarray(s.solid_mesh.nodes), np.asarray(s.solid.displacement)
    iface = np.asarray(s.interface_nodes)
    verts = iface[iface < s.solid_mesh.linear_mesh.num_nodes]
    error = float(np.max(np.abs(u[verts, 2] - (a - 1) * nodes[verts, 2])) / abs(a - 1))
    record_property("relative_error", error)
    print(f"K3 (a) nu {nu}: a - 1 = {a - 1:.6e}, largest relative error {error:.2e}")
    assert error <= 1e-6, error


def own_convective(flow, rho):
    """int rho (u . grad) u dx on the P2 fluid mesh by a 3 x 3 x 3 collapsed Gauss rule (exact for its degree 3)."""
    g, w = np.polynomial.legendre.leggauss(3)
    g, w = (g + 1) / 2, w / 2
    pts, wts = [], []
    for i, a in enumerate(g):
        for j, b in enumerate(g):
            for k, c in enumerate(g):
                x = a
                y = b * (1 - a)
                z = c * (1 - a) * (1 - b)
                pts.append((x, y, z))
                wts.append(w[i] * w[j] * w[k] * (1 - a) ** 2 * (1 - b))
    pts, wts = np.array(pts), np.array(wts)
    lam = np.column_stack([1 - pts.sum(axis=1), pts])                                    # (Q, 4)
    N = np.column_stack([lam * (2 * lam - 1)] + [4 * lam[:, a] * lam[:, b] for a, b in TET10_EDGES])
    dl = np.array([[-1, -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)                 # d lambda / d xi
    dN = np.zeros((len(pts), 10, 3))
    for n in range(4):
        dN[:, n] = (4 * lam[:, n] - 1)[:, None] * dl[n]
    for e, (a, b) in enumerate(TET10_EDGES):
        dN[:, 4 + e] = 4 * (lam[:, a][:, None] * dl[b] + lam[:, b][:, None] * dl[a])
    mesh = flow.mesh
    X, T, U = np.asarray(mesh.nodes), np.asarray(mesh.tets), np.asarray(flow.velocity)
    total = np.zeros(3)
    for t in T:
        x = X[t[:4]]
        J = np.stack([x[1] - x[0], x[2] - x[0], x[3] - x[0]], axis=1)
        det = abs(np.linalg.det(J))
        Jinv = np.linalg.inv(J)
        ue = U[t]
        u = N @ ue                                                                       # (Q, 3)
        grad = np.einsum("qnk,ki,nc->qci", dN, Jinv, ue)                                 # du_c / dx_i
        total += rho * det * np.einsum("q,qi,qci->c", wts, u, grad)
    return total


def balance_ok(r, record_property=None):
    b = r.balance
    if record_property is not None:
        for k, v in b.items():
            if k != "convective_integral":
                record_property(k, v)
    print("balance", {k: v for k, v in b.items() if k != "convective_integral"})
    assert b["F1"] <= 1e-13 and b["F2_free"] <= 1e-9 and b["F2_reaction"] <= 1e-9
    assert b["F3"] <= 1e-10 and b["F4"] <= 1e-8
    mine = own_convective(r.solved.flow, r.solver_arguments["mass_density"])
    theirs = np.asarray(b["convective_integral"])
    scale = max(float(np.linalg.norm(mine)), 1e-300)
    assert float(np.linalg.norm(theirs - mine)) <= 1e-12 * scale or scale < 1e-14, (theirs, mine)


def test_k3_b_the_interface_balance_closes_on_the_examples(plate_result, layer_result, record_property):
    balance_ok(plate_result, record_property)
    balance_ok(layer_result)


# ----------------------------------------------------------------------------- K4

def interface_named():
    data = plate()
    data["geometry"]["components"]["duct"]["selections"] = {"interface": {"boundary": "domain.x1"}}
    return data


def two_fluids():
    data = plate()
    data["geometry"]["components"]["duct"]["features"].append(
        {"name": "pocket", "type": "box", "xmin": 1.0, "xmax": 1.2, "ymin": 0.1, "ymax": 0.3, "zmin": -0.3,
         "zmax": -0.1, "material": "water"})
    data["materials"]["water"] = {"mass_density": "1000 kg/m^3", "dynamic_viscosity": "1e-3 Pa s"}
    return data


def no_interface():
    """The plate inside a void box: it touches no fluid."""
    data = plate(displacement_probes={})
    feats = data["geometry"]["components"]["duct"]["features"]
    feats.insert(0, {"name": "gap", "type": "box", "xmin": 0.35, "xmax": 0.55, "ymin": 0, "ymax": 0.25,
                     "zmin": -0.25, "zmax": 0, "material": None})
    return data


def floating():
    return plate(prescribed_displacement={}, symmetry=["z1"])


def enclosed():
    return plate(prescribed_velocity={k: ["0 m/s", "0 m/s", "0 m/s"] for k in ("x0", "x1", "y0", "y1", "z0")})


def slip_without_solid():
    data = plate(symmetry=[])
    data["physics"]["fsi"]["prescribed_velocity"]["z1"] = {"z": "0 m/s"}
    return data


def inflow_on_free_solid():
    data = plate()
    data["geometry"]["components"]["duct"]["features"][0].update({"xmin": 0.0, "xmax": 0.1})
    return data


def builder_route():
    data = plate()
    data["geometry"]["components"]["duct"]["features"].append(
        {"name": "rod", "type": "cylinder", "cx": 1.0, "cy": 0.2, "r": 0.05, "zmin": -0.3, "zmax": -0.1,
         "material": None})
    return data


def two_displacements():
    data = plate()
    data["physics"]["fsi"]["prescribed_displacement"]["z1"] = {"z": "0.001 m"}
    data["physics"]["fsi"]["symmetry"] = []
    data["physics"]["fsi"]["prescribed_velocity"]["z1"] = {"z": "0 m/s"}
    data["physics"]["fsi"]["prescribed_displacement"]["y0"] = ["0 m", "0 m", "0 m"]
    return data


PRE_SOLVE = [
    ("solid_regions missing", lambda: without(plate(), "physics", "fsi", "solid_regions"), None,
     "physics.fsi.solid_regions"),
    ("solid_regions empty", lambda: plate(solid_regions=[]), "E-KEY-MISSING", "physics.fsi.solid_regions"),
    ("unknown region", lambda: plate(solid_regions=["plank"]), "E-SELECTION-UNKNOWN", "physics.fsi.solid_regions[0]"),
    ("a region named twice", lambda: plate(solid_regions=["plate", "plate"]), "E-CONTRACT",
     "physics.fsi.solid_regions"),
    ("every region solid", lambda: plate(solid_regions=["plate", "background"]), "E-CONTRACT",
     "physics.fsi.solid_regions"),
    ("two fluid materials", two_fluids, "E-CONTRACT", "materials"),
    ("model missing", lambda: without(plate(), "physics", "fsi", "model"), None, "physics.fsi.model"),
    ("an unknown model", lambda: plate(model={"type": "hooke"}), None, "physics.fsi.model.type"),
    ("mooney_rivlin without c01_fraction", lambda: plate(model={"type": "mooney_rivlin"}), "E-KEY-MISSING",
     "physics.fsi.model.c01_fraction"),
    ("c01_fraction above 1", lambda: plate(model={"type": "mooney_rivlin", "c01_fraction": 2}), "E-DOMAIN",
     "physics.fsi.model.c01_fraction"),
    ("terms on mooney_rivlin", lambda: plate(model={"type": "mooney_rivlin", "c01_fraction": 0.1,
                                                    "terms": [{"weight": 1, "exponent": 2}]}), "E-CONTRACT",
     "physics.fsi.model.terms"),
    ("an ogden term with m a <= 0", lambda: plate(model={"type": "ogden", "terms": [{"weight": 1, "exponent": -2}]}),
     "E-DOMAIN", "physics.fsi.model.terms[0]"),
    ("a physmat fluid", lambda: json.loads(json.dumps(plate()).replace('"material": "oil"',
                                                                       '"material": "physmat:dry_air_vs_temperature"')),
     None, "materials.physmat:dry_air_vs_temperature"),
    ("a missing solid property", lambda: without(plate(), "materials", "rubber", "poisson_ratio"),
     "E-PROPERTY-MISSING", "materials.rubber.poisson_ratio"),
    ("a missing fluid property", lambda: without(plate(), "materials", "oil", "mass_density"),
     "E-PROPERTY-MISSING", "materials.oil.mass_density"),
    ("poisson_ratio 0.5", lambda: json.loads(json.dumps(plate()).replace('"poisson_ratio": 0.4',
                                                                         '"poisson_ratio": 0.5')),
     "E-DOMAIN", "materials.rubber.poisson_ratio"),
    ("a tag named interface", interface_named, "E-CONTRACT", "geometry.components.duct.selections.interface"),
    ("interface as a velocity name", lambda: plate(prescribed_velocity={"interface": ["0 m/s"] * 3}), None,
     "physics.fsi.prescribed_velocity.interface"),
    ("an unknown boundary", lambda: plate(prescribed_velocity={"inlet": ["0 m/s"] * 3}), "E-SELECTION-UNKNOWN",
     "physics.fsi.prescribed_velocity.inlet"),
    ("a velocity of two components", lambda: plate(prescribed_velocity={"x0": ["0 m/s", "0 m/s"]}), None,
     "physics.fsi.prescribed_velocity.x0"),
    ("a velocity and a traction on one name", lambda: plate(traction={"x0": ["0 Pa"] * 3}), "E-CONTRACT",
     "physics.fsi.traction.x0"),
    ("symmetry and a velocity on one name", lambda: plate(symmetry=["z1", "x0"]), "E-CONTRACT",
     "physics.fsi.symmetry[1]"),
    ("no displacement and no symmetry", lambda: plate(prescribed_displacement={}, symmetry=[]), "E-KEY-MISSING",
     "physics.fsi.prescribed_displacement"),
    ("schur_complement with direct", lambda: plate(schur_complement="lsc"), "E-CONTRACT",
     "physics.fsi.schur_complement"),
    ("load_steps 51", lambda: plate(load_steps=51), "E-DOMAIN", "physics.fsi.load_steps"),
    ("relative_tolerance 1", lambda: plate(relative_tolerance=1), "E-DOMAIN", "physics.fsi.relative_tolerance"),
    ("an unknown coupling", lambda: plate(coupling="newton"), None, "physics.fsi.coupling"),
    ("a body force", lambda: plate(body_force_density=["0 N/m^3", "-1 N/m^3", "0 N/m^3"]), "E-CONTRACT",
     "physics.fsi.body_force_density"),
    ("supports", lambda: plate(supports={"y0": "fixed"}), "E-CONTRACT", "physics.fsi.supports"),
    ("element_order", lambda: plate(element_order=2), "E-CONTRACT", "physics.fsi.element_order"),
    ("spectral_radius", lambda: plate(spectral_radius=0.8), "E-CONTRACT", "physics.fsi.spectral_radius"),
    ("fluid_region", lambda: plate(fluid_region="background"), "E-CONTRACT", "physics.fsi.fluid_region"),
    ("a transient study", lambda: {**plate(), "study": {"type": "transient", "time": ["0 s", "1 s"]}}, None,
     "study"),
    ("plots", lambda: {**plate(), "results": {"save_fields": True, "plots": True}}, "E-CONTRACT", "results.plots"),
    ("a force group without tags", lambda: plate(force_boundaries={"none": []}), "E-KEY-MISSING",
     "physics.fsi.force_boundaries.none"),
    ("a force on an unknown tag", lambda: plate(force_boundaries={"p": ["inlet"]}), "E-SELECTION-UNKNOWN",
     "physics.fsi.force_boundaries.p[0]"),
    ("the builder route", builder_route, "E-CONTRACT", "geometry.components.duct"),
    # after meshing
    ("no interface", no_interface, "E-CONTRACT", "physics.fsi.solid_regions"),
    ("velocity on a solid-only name", lambda: plate(prescribed_displacement={"y0": ["0 m"] * 3, "x1": ["0 m"] * 3}),
     "E-SELECTION-UNKNOWN", "physics.fsi.prescribed_displacement.x1"),
    ("a floating solid", floating, "E-CONTRACT", "physics.fsi.prescribed_displacement"),
    ("an enclosed fluid", enclosed, "E-CONTRACT", "physics.fsi.prescribed_velocity"),
    ("a slip plane the solid leaves", slip_without_solid, "E-CONTRACT", "physics.fsi.prescribed_velocity.z1"),
    ("an inflow on a free solid", inflow_on_free_solid, "E-CONTRACT", "physics.fsi.prescribed_velocity.x0"),
    ("two displacement values at a node", two_displacements, "E-CONTRACT", "physics.fsi.prescribed_displacement.z1"),
    ("a probe outside the solid", lambda: plate(displacement_probes={"tip": ["0.7 m", "0.2 m", "-0.1 m"]}),
     "E-SELECTION-UNKNOWN", "physics.fsi.displacement_probes.tip"),
    ("a probe of two components", lambda: plate(displacement_probes={"tip": ["0.45 m", "0.1 m"]}), None,
     "physics.fsi.displacement_probes.tip"),
]


def stub_engine(monkeypatch):
    def fail(*_a, **_k):
        raise AssertionError("the engine was called")
    monkeypatch.setattr(engine, "solve_fsi_steady_3d", fail)


def refusal(build):
    with pytest.raises(DocumentError) as info:
        solved(build())
    exc = info.value
    return [(d.code, d.path) for d in getattr(exc, "diagnostics", ())] or [(exc.code, exc.path)]


@pytest.mark.parametrize("build, code, path", [(b, c, p) for _n, b, c, p in PRE_SOLVE],
                         ids=[n for n, *_rest in PRE_SOLVE])
def test_k4_refusals_before_the_solve(build, code, path, monkeypatch):
    stub_engine(monkeypatch)
    found = refusal(build)
    assert any(p.startswith(path) and (code is None or c == code) for c, p in found), found


def test_k4_field_size(monkeypatch):
    stub_engine(monkeypatch)
    monkeypatch.setattr(fsi3d, "MAXIMUM_FIELD_BYTES", 1000)
    assert refusal(layer) == [("E-DOMAIN", "physics.fsi")]


def test_k4_a_solve_that_does_not_converge_is_e_domain(tmp_path):
    with pytest.raises(DocumentError) as info:
        solved(layer(iteration_limit=1, relative_tolerance=1e-15))
    assert (info.value.code, info.value.path) == ("E-DOMAIN", "physics.fsi")
    assert "did not converge" in str(info.value)


# ----------------------------------------------------------------------------- K5

def test_k5_units(layer_result):
    data = layer()
    comp = data["geometry"]["components"]["cube"]
    comp["length_unit"] = "mm"
    comp["domain"] = {"xmin": 0, "xmax": 1000, "ymin": 0, "ymax": 1000, "zmin": 0, "zmax": 2000}
    for lay in comp["features"][0]["layers"]:
        lay["thickness"] = 1000
    data["materials"]["water"].update({"mass_density": "0.001 g/cm^3", "dynamic_viscosity": "1 Pa s"})
    data["materials"]["rubber"]["youngs_modulus"] = "1 MPa"
    p = data["physics"]["fsi"]
    p["traction"] = {"z1": ["0 MPa", "0 MPa", "-0.001 MPa"]}
    p["prescribed_displacement"] = {"z0": {"z": "0 mm"}}
    p["displacement_probes"] = {"corner": ["1000 mm", "1000 mm", "1000 mm"]}
    data["mesh"] = {"element_size": "500 mm"}
    other = solved(data)
    a, b = layer_result.arrays(), other.arrays()
    assert sorted(a) == sorted(b)
    for name in a:
        assert a[name].tobytes() == b[name].tobytes(), name
    assert layer_result.probes["corner"].tobytes() == other.probes["corner"].tobytes()
    assert layer_result.forces["block"].tobytes() == other.forces["block"].tobytes()


# ----------------------------------------------------------------------------- K7

def codes(result):
    return [d.code for d in result.doc.diagnostics]


def test_k7_the_stability_notice_is_in_every_result_once(plate_result, layer_result):
    for r in (plate_result, layer_result):
        assert codes(r).count("I-FSI3D-NO-STABILITY-CHECK") == 1
        assert r.summary()["stability"] == "not checked"
    assert "I-FSI3D-NO-STABILITY-CHECK" not in [c for c, _p in refusal(lambda: plate(solid_regions=[]))]


def stretched_layer(**physics):
    data = layer(**physics)
    data["geometry"]["components"]["cube"]["domain"].update({"xmax": 12, "ymax": 12})
    data["mesh"] = {"element_size": "6 m"}
    data["physics"]["fsi"]["displacement_probes"] = {}
    return data


def test_k7_stretched_cells_warn_with_gmres_only():
    """On a stretched mesh, "gmres" warns before the first solve: the converged run carries W-FSI3D-STRETCHED-CELLS
    once, and a run refused as E-DOMAIN (here the coupling stopped by iteration_limit 1) carries the warning's
    words in its refusal; "direct" runs without the warning. Before the 3D flow solver measured continuity with the
    momentum's velocity scale, the fluid at rest stalled "gmres", and this test checked the refusal of that stall."""
    assert codes(solved(stretched_layer(solver="gmres"))).count("W-FSI3D-STRETCHED-CELLS") == 1
    with pytest.raises(DocumentError) as info:
        solved(stretched_layer(solver="gmres", iteration_limit=1))
    assert info.value.code == "E-DOMAIN" and "W-FSI3D-STRETCHED-CELLS" in str(info.value)
    r = solved(stretched_layer())
    assert r.meshed.edge_ratio > 4 and "W-FSI3D-STRETCHED-CELLS" not in codes(r)


def test_k7_squeezed_cells_are_carried_through(monkeypatch, layer_result):
    assert "W-FSI3D-SQUEEZED-CELLS" not in codes(layer_result)
    assert layer_result.summary()["smallest_volume_ratio"] > 0.3
    monkeypatch.setattr(engine, "SQUEEZE_WARNING", 1.01)
    assert codes(solved(layer())).count("W-FSI3D-SQUEEZED-CELLS") == 1


def test_k7_direct_memory_and_unknown_engine_warnings(monkeypatch):
    import warnings as w
    real = engine.solve_fsi_steady_3d

    def noisy(*a, **k):
        w.warn("a new warning of the engine", UserWarning)
        w.warn("the flow has 9 unknowns and solver='direct'; its sparse LU is estimated to need about 9 GiB",
               ResourceWarning)
        return real(*a, **k)
    monkeypatch.setattr(engine, "solve_fsi_steady_3d", noisy)
    found = codes(solved(layer()))
    assert found.count("W-FSI3D-ENGINE") == 1 and found.count("W-FSI3D-DIRECT-MEMORY") == 1
    monkeypatch.setattr(engine, "solve_fsi_steady_3d", real)
    monkeypatch.setattr(fsi3d, "DIRECT_MEMORY_WARNING_GIB", 0.1)
    assert codes(solved(layer())).count("W-FSI3D-DIRECT-MEMORY") == 1


def test_k7_balance_warning_and_thin_solid(monkeypatch, plate_result, layer_result):
    assert "W-FSI3D-BALANCE" not in codes(plate_result) + codes(layer_result)
    original = fsi3d.interface_balance

    def off(*a, **k):
        return {**original(*a, **k), "F1": 1e-9}
    monkeypatch.setattr(fsi3d, "interface_balance", off)
    assert codes(solved(layer())).count("W-FSI3D-BALANCE") == 1
    # the thin solid: W-FSI3D-THIN-SOLID (L5, test_l5_*); the plate example's cells are not flat enough (3.55)
    assert "W-FSI3D-THIN-SOLID" not in codes(plate_result) + codes(layer_result)


# ----------------------------------------------------------------------------- K8

def test_k8_a_name_on_both_sides_is_split_by_side(plate_result):
    m = plate_result.meshed
    for tag in ("y0", "z1"):
        whole = np.asarray(m.mesh.tagged_faces[tag])
        f, s = len(m.fluid.tagged_faces[tag]), len(m.solid.tagged_faces[tag])
        assert f + s == len(whole) and f > 0 and s > 0
    assert m.faces_used["prescribed_displacement"]["y0"] == len(m.solid.tagged_faces["y0"])
    assert m.faces_used["prescribed_velocity"]["y0"] == len(m.fluid.tagged_faces["y0"])
    s = plate_result.solved
    sq, u = s.solid_mesh, np.asarray(s.solid.displacement)
    clamp = np.unique(np.asarray(sq.tagged_faces["y0"]))
    assert float(np.max(np.abs(u[clamp]))) <= 1e-15
    sym = np.unique(np.asarray(sq.tagged_faces["z1"]))
    assert float(np.max(np.abs(u[sym, 2]))) <= 1e-15
    flow = s.flow
    v = np.asarray(flow.velocity)
    floor = np.unique(np.asarray(flow.mesh.tagged_faces["y0"]))
    assert float(np.max(np.abs(v[floor]))) <= 1e-15
    plane = np.unique(np.asarray(flow.mesh.tagged_faces["z1"]))
    assert float(np.max(np.abs(v[plane, 2]))) <= 1e-15


# ----------------------------------------------------------------------------- K9

@pytest.mark.slow
def test_k9_the_size_limits_are_refused_before_the_solve(monkeypatch):
    stub_engine(monkeypatch)
    big = plate(solver="direct")
    big["mesh"] = {"element_size": "0.04 m"}             # 114,111 flow unknowns: 8.95 GiB estimated
    with pytest.raises(DocumentError) as info:             # meshed once: the refusal's code, path and message
        solved(big)
    exc = info.value
    found = [(d.code, d.path) for d in getattr(exc, "diagnostics", ())] or [(exc.code, exc.path)]
    assert found == [("E-MESH-COUNT", "mesh.element_size")]
    assert "GiB" in str(exc) and "min" in str(exc)
    monkeypatch.setattr(fsi3d, "GMRES_UNKNOWN_LIMIT", 1000)
    assert refusal(lambda: plate(solver="gmres")) == [("E-MESH-COUNT", "mesh.element_size")]
    monkeypatch.setattr(fsi3d, "SOLID_UNKNOWN_LIMIT", 100)
    assert refusal(plate) == [("E-MESH-COUNT", "mesh.element_size")]


def test_k9_the_size_limits_are_refused_before_the_solve_on_a_small_mesh(monkeypatch):
    """The default run's form of K9 (the full form, slow, meshes the plate at 114,111 flow unknowns): the "direct"
    memory limit patched below the layer example's estimate refuses it before the solve, E-MESH-COUNT at
    mesh.element_size with the memory and time estimates in the message; the "gmres" and solid limits patched
    likewise refuse the plate example."""
    stub_engine(monkeypatch)
    with monkeypatch.context() as m:
        m.setattr(fsi3d, "DIRECT_MEMORY_LIMIT_GIB", 0.1)
        with pytest.raises(DocumentError) as info:
            solved(layer(solver="direct"))
    exc = info.value
    found = [(d.code, d.path) for d in getattr(exc, "diagnostics", ())] or [(exc.code, exc.path)]
    assert found == [("E-MESH-COUNT", "mesh.element_size")]
    assert "GiB" in str(exc) and "min" in str(exc)
    monkeypatch.setattr(fsi3d, "GMRES_UNKNOWN_LIMIT", 1000)
    assert refusal(lambda: plate(solver="gmres")) == [("E-MESH-COUNT", "mesh.element_size")]
    monkeypatch.setattr(fsi3d, "SOLID_UNKNOWN_LIMIT", 100)
    assert refusal(plate) == [("E-MESH-COUNT", "mesh.element_size")]


def test_k9_the_estimates_match_the_anchors():
    """The constants of section 7.1 against the engine's measured runs (the rerun of amendment 3)."""
    anchors = [(28_549, "direct", 4.5 * 60, 0.72), (36_319, "direct", 3.8 * 60, 0.60),
               (200_550, "gmres", 48.6 * 60, 3.86), (200_550, "gmres", 76.1 * 60, 4.01)]
    for n, solver, seconds, gb in anchors:
        t = fsi3d.estimate_seconds(n, solver, 1)
        m = fsi3d.estimate_memory_gib(n, solver) * 1.073741824
        assert 1 / 3 <= t / seconds <= 3 and 1 / 3 <= m / gb <= 3, (n, solver, t, seconds, m, gb)
    assert fsi3d.estimate_memory_gib(140_696, "direct") > fsi3d.DIRECT_MEMORY_LIMIT_GIB


# ----------------------------------------------------------------------------- K10

def test_k10_a_failed_run_leaves_its_history_and_no_result(tmp_path):
    folder = tmp_path / "out" / "progress"
    with pytest.raises(DocumentError) as info:
        fsi3d.run(Document.from_dict(layer(iteration_limit=1, relative_tolerance=1e-15)), verbose=False,
                  progress=folder)
    assert info.value.code == "E-DOMAIN"
    status = json.loads((folder / "status.json").read_text(encoding="utf-8"))
    assert status["state"] == "failed" and status["code"] == "E-DOMAIN" and status["path"] == "physics.fsi"
    lines = [json.loads(x) for x in (folder / "coupling.jsonl").read_text(encoding="utf-8").splitlines()]
    assert len(lines) == 2 and not any(x["converged"] for x in lines)
    assert sorted(p.name for p in (tmp_path / "out").iterdir()) == ["progress"]


def test_k10_a_saved_run_removes_its_progress(tmp_path, layer_result):
    out = tmp_path / "out"
    r = fsi3d.run(Document.from_dict(layer(load_steps=2)), verbose=False, progress=out / "progress")
    lines = [json.loads(x) for x in (out / "progress" / "coupling.jsonl").read_text(encoding="utf-8").splitlines()]
    assert [x["change"] for x in lines] == [c for h in r.solved.load_step_histories for c in h]
    last = np.load(out / "progress" / "load_step_2.npz")
    assert last["displacement"].tobytes() == np.asarray(r.solved.solid.displacement).tobytes()
    assert (out / "progress" / "load_step_1.npz").exists()
    r.save(out)
    assert sorted(p.name for p in out.iterdir()) == ["fields.npz", "log.txt", "model.json", "summary.json"]
    plain = fsi3d.run(Document.from_dict(layer(load_steps=2)), verbose=False)
    assert np.asarray(plain.solved.solid.displacement).tobytes() == last["displacement"].tobytes()


def test_k10_events_through_simcase_run():
    events = []
    r = run(Document.from_dict(layer()), verbose=False, on_event=events.append)
    assert [e["change"] for e in events] == list(r.solved.coupling_history)
    assert events[-1]["converged"] and all(e["event"] == "coupling_iteration" for e in events)


KILLED = """
import json, os, signal, sys
from pathlib import Path
from simcase import Document, fsi3d
data = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
folder = Path(sys.argv[2])
real = fsi3d.Progress.write
def write(self, record):
    real(self, record)
    if record["converged"] and int(record["load_step"]) == 2:
        os.kill(os.getpid(), signal.SIGKILL)
fsi3d.Progress.write = write
fsi3d.run(Document.from_dict(data), verbose=False, progress=folder)
"""


@pytest.mark.skipif(not hasattr(signal, "SIGKILL"), reason="SIGKILL is a POSIX signal")
def test_k10_a_killed_run_leaves_its_lines_and_checkpoints(tmp_path):
    doc = tmp_path / "doc.json"
    doc.write_text(json.dumps(layer(load_steps=3)), encoding="utf-8")
    folder = tmp_path / "out" / "progress"
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(p for p in sys.path if p)}
    out = subprocess.run([sys.executable, "-c", KILLED, str(doc), str(folder)], cwd=ROOT, env=env,
                         capture_output=True, text=True)
    assert out.returncode == -signal.SIGKILL, out.stderr
    status = json.loads((folder / "status.json").read_text(encoding="utf-8"))
    assert status["state"] == "running"
    lines = [json.loads(x) for x in (folder / "coupling.jsonl").read_text(encoding="utf-8").splitlines()]
    assert [x["load_step"] for x in lines if x["converged"]] == [1, 2]
    for k in (1, 2):
        assert np.load(folder / f"load_step_{k}.npz")["displacement"].shape[1] == 3
    assert not (folder / "load_step_3.npz").exists()


# ----------------------------------------------------------------------------- K11

def test_k11_the_probe_evaluator_reproduces_a_quadratic_field(layer_result):
    q = layer_result.solved.solid_mesh
    x = np.asarray(q.nodes)

    def f(p):
        return np.stack([1 + p[:, 0] ** 2 - 2 * p[:, 1] * p[:, 2], p[:, 0] * p[:, 1] + 3 * p[:, 2],
                         p[:, 2] ** 2 - p[:, 0]], axis=1)
    rng = np.random.default_rng(7)
    points = rng.random((200, 3)) * [1, 1, 1]
    got = fsi3d.evaluate_p2(q, f(x), points)
    error = float(np.max(np.abs(got - f(points))) / np.max(np.abs(f(points))))
    assert error <= 1e-12, error


# ----------------------------------------------------------------------------- summary and files

def test_summary_and_files(plate_result, tmp_path):
    out = plate_result.save(tmp_path / "run")
    assert sorted(p.name for p in out.iterdir()) == ["fields.npz", "log.txt", "model.json", "summary.json"]
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "fsi.steady3d-result-v1" and summary["mesh_route"] == "meshloom"
    assert summary["model"] == "St. Venant–Kirchhoff"
    assert summary["force_boundaries"]["plate"]["unit"] == "N"
    assert set(summary["interface_balance"]) == {"F1", "F2_free", "F2_reaction", "F3", "F4"}
    assert summary["estimate"]["flow_unknowns"] > 0 and summary["estimate"]["measured_seconds"] > 0
    fields = np.load(out / "fields.npz")
    moved = fields["position"][: len(fields["fluid_node_coordinates"])] - fields["fluid_node_coordinates"]
    assert float(np.max(np.abs(moved))) > 0
    with pytest.raises(FileExistsError):
        plate_result.save(out)


# ----------------------------------------------------------------------------- G

DIGEST = """
def digest(result):
    import hashlib
    import numpy as np
    h = hashlib.sha256()
    for name, a in result.arrays().items():
        h.update(name.encode())
        h.update(np.ascontiguousarray(a).tobytes())
    for v in (*result.probes.values(), *result.forces.values()):
        h.update(np.ascontiguousarray(v).tobytes())
    return h.hexdigest()
"""
exec(DIGEST)


def test_g_determinism(layer_result, tmp_path):
    data = layer()
    first = digest(layer_result)
    assert digest(solved(data)) == first
    path = tmp_path / "doc.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    code = (DIGEST + "\nimport json\nfrom simcase import Document, run\n"
            f"print(digest(run(Document.from_dict(json.load(open({str(path)!r}))), verbose=False)))\n")
    env = {**os.environ, "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS", "1"),
           "PYTHONPATH": os.pathsep.join(p for p in sys.path if p)}
    out = subprocess.run([sys.executable, "-c", code], cwd=ROOT, env=env, capture_output=True, text=True, check=True)
    assert out.stdout.strip().splitlines()[-1] == first


# ----------------------------------------------------------------------------- K2 (slow)

K2_REFERENCE = {"ux": 5.7754e-5, "drag": 1.36275}          # the engine's L1 result (measured, amendment-3 rerun)
K2_BOUND = 0.05


def k2_document():
    data = plate()
    comp = data["geometry"]["components"]["duct"]
    comp["features"][0]["element_size"] = "0.05 m"
    data["mesh"] = {"element_size": "0.08 m"}
    return data


def biparabola(peak=0.2):
    def inflow(points):
        p = np.asarray(points, float).reshape(-1, 3)
        y, z = p[:, 1], p[:, 2]
        u = peak * y * (0.4 - y) * (0.4 ** 2 - z ** 2) / (0.2 ** 2 * 0.4 ** 2)
        return np.column_stack([u, 0 * u, 0 * u])
    return inflow


def k2_run():
    doc = Document.from_dict(k2_document())
    doc.validate()
    doc = doc.copy()
    doc.validate()
    meshed = fsi3d.build(doc)
    est = fsi3d.estimates(doc, meshed)
    kwargs, taken = fsi3d.solver_arguments(doc, meshed)
    velocity = {"x0": biparabola()}
    velocity.update({t: (0.0, 0.0, 0.0) for t in ("y0", "y1", "z0")})     # the bi-parabola is zero on the walls
    velocity["z1"] = kwargs["prescribed_velocity"]["z1"]
    kwargs["prescribed_velocity"] = velocity
    start = time.perf_counter()
    solved_ = engine.solve_fsi_steady_3d(meshed.mesh, **kwargs)
    seconds = time.perf_counter() - start
    r = fsi3d.Fsi3DRunResult(doc, meshed, kwargs, taken, solved_, {"mesh": meshed.seconds, "solve": seconds}, [],
                             est, fsi3d._peak_rss_gib())
    return r, est, seconds


@pytest.mark.slow
def test_k2_richters_plate_at_l1_size_and_k9_calibration(record_property):
    r, est, seconds = k2_run()
    a, drag = r.probes["A"][0], r.forces["plate"][0]
    err = {"ux": a / K2_REFERENCE["ux"] - 1, "drag": drag / K2_REFERENCE["drag"] - 1}
    for k, v in err.items():
        record_property(k, v)
    print("K2", {"ux": a, "drag": drag, "errors": err, "flow_unknowns": est["flow_unknowns"],
                 "iterations": [len(h) for h in r.solved.load_step_histories], "seconds": seconds,
                 "estimate": est, "peak_rss_gib": r.peak_rss_gib})
    assert est["flow_unknowns"] == 25_503
    balance_ok(r, record_property)
    t_ratio = est["seconds"] / seconds
    m_ratio = est["memory_gib"] / r.peak_rss_gib
    record_property("time_ratio", t_ratio)
    record_property("memory_ratio", m_ratio)
    assert 1 / 3 <= t_ratio <= 3 and 1 / 3 <= m_ratio <= 3, (t_ratio, m_ratio)
    for k, v in err.items():
        assert abs(v) <= K2_BOUND, (k, v)


# ----------------------------------------------------------------------------- later checks

def traction_duct(element="0.5 m", symmetric_sides=False):
    """A square duct (0, 4) x (0, 1) x (0, 1) m over a stiff solid layer (z from -0.5, base clamped): 700 Pa on the
    inlet (traction on `left`), the outlet open, the lid z1 and the sides no-slip, the floor the interface. With
    ``symmetric_sides`` the duct is a channel of width 0.5 m whose sides are symmetry planes."""
    data = {"openphysics": "0.3", "name": "traction duct",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "m",
                "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 0.5 if symmetric_sides else 1, "zmin": -0.5,
                           "zmax": 1},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": -0.5, "layers": [
                    {"name": "floor", "thickness": 0.5, "material": "steel", "region": "floor"},
                    {"name": "water", "thickness": 1, "material": "water", "region": "water"}]}]}}},
            "materials": {"water": {"mass_density": "1 kg/m^3", "dynamic_viscosity": "1 Pa s", "source": "test"},
                          "steel": {"youngs_modulus": "1e9 Pa", "poisson_ratio": 0.3, "source": "test"}},
            "physics": {"fsi": {
                "type": "fsi.steady3d", "solid_regions": ["floor"], "model": {"type": "st_venant_kirchhoff"},
                "prescribed_velocity": {t: ["0 m/s"] * 3 for t in ("z1",) + (() if symmetric_sides
                                                                             else ("bottom", "top"))},
                "traction": {"left": ["700 Pa", "0 Pa", "0 Pa"]},
                "prescribed_displacement": {"z0": ["0 m", "0 m", "0 m"]},
                "force_boundaries": {"interface": ["interface"], "lid": ["z1"],
                                     **({} if symmetric_sides else {"bottom": ["bottom"], "top": ["top"]})}}},
            "mesh": {"element_size": element}, "study": {"type": "single"},
            "results": {"save_fields": True, "plots": False}}
    if symmetric_sides:
        data["physics"]["fsi"]["symmetry"] = ["bottom", "top"]
    return data


@pytest.fixture(scope="module")
def duct_result():
    return solved(traction_duct())


@pytest.mark.slow
def test_l1_force_boundaries_beside_a_traction_face_follow_the_engine(duct_result, record_property):
    """L1 (registered before the fix): force_boundaries of `interface` is the engine's interface force, the sum of
    fluid_interface_force, within 1e-12 of its norm. The kind's earlier force summed the residual, which at the nodes
    the floor shares with the inlet holds the traction's load and at those it shares with the side walls their
    reaction: 119.59 N against the engine's 153.66 N in x at 0.5 m cells (145.52 against 168.73 N at 0.25 m)."""
    engine_force = np.asarray(duct_result.solved.fluid_interface_force).sum(axis=0)
    kind_force = np.asarray(duct_result.forces["interface"])
    error = float(np.max(np.abs(kind_force - engine_force)) / np.linalg.norm(engine_force))
    record_property("relative_difference", error)
    assert error <= 1e-12, (kind_force, engine_force)


def short_traction_duct():
    """The duct of L1 shortened to 1 m (0.5 m cells): the default run's form of L1 (a) and L2."""
    data = traction_duct()
    data["geometry"]["components"]["c"]["domain"]["xmax"] = 1
    return data


@pytest.fixture(scope="module")
def short_duct_result():
    return solved(short_traction_duct())


def test_l1_force_boundaries_beside_a_traction_face_follow_the_engine_on_a_short_duct(short_duct_result):
    """L1 (a) on the short duct (the registered 4 m duct is slow): force_boundaries of `interface` equals the sum of
    fluid_interface_force within 1e-12 of its norm. Before the fix: 99.24 N against 134.62 N in x."""
    engine_force = np.asarray(short_duct_result.solved.fluid_interface_force).sum(axis=0)
    kind_force = np.asarray(short_duct_result.forces["interface"])
    assert float(np.max(np.abs(kind_force - engine_force)) / np.linalg.norm(engine_force)) <= 1e-12


def test_l2_the_balance_of_a_short_pressure_driven_duct_closes_without_a_warning(short_duct_result):
    """L2 on the short duct: F4 <= 1e-8 and no W-FSI3D-BALANCE. Before the fixes of L2 and L3: F4 = 0.744 and the warning."""
    assert short_duct_result.balance["F4"] <= 1e-8, short_duct_result.balance
    assert "W-FSI3D-BALANCE" not in {d.code for d in short_duct_result.doc.diagnostics}


def test_l1_the_channel_walls_carry_the_inlet_force_less_the_momentum_flux(record_property):
    """Post hoc (added after the registered duct case): in the channel with symmetry sides the floor (the
    interface) and the lid together carry p A less the convective momentum flux, int rho (u . grad) u dx, within
    1e-3 of p A (measured: 2.0e-7 at 0.5 m cells). Before the fix they carried 287.0 N of 345.4 N."""
    r = solved(traction_duct(symmetric_sides=True))
    walls = r.forces["interface"][0] + r.forces["lid"][0]
    expected = 700.0 * 0.5 - r.balance["convective_integral"][0]
    record_property("relative_error", abs(walls - expected) / 350.0)
    assert abs(walls - expected) <= 1e-3 * 350.0, (walls, expected)


@pytest.mark.slow
def test_l2_the_balance_of_a_pressure_driven_duct_closes_without_a_warning(duct_result, record_property):
    """L2 (registered before the fix): F4 sums the momentum residual of the held rows and the traction's load of the
    free rows against the convective integral, so a traction load at held rows (the inlet's edges on the walls) is
    not counted twice. On the duct: F4 <= 1e-8 (the K3 (b) gate) and no W-FSI3D-BALANCE. Before: F4 = 0.167 and the
    warning."""
    b = duct_result.balance
    record_property("F4", b["F4"])
    assert b["F4"] <= 1e-8, b
    assert "W-FSI3D-BALANCE" not in {d.code for d in duct_result.doc.diagnostics}


def two_blocks(p=1000.0):
    """A fluid layer (0, 1)^2 x (1, 2) at rest between two blocks below and above it (E 1 MPa, nu 0.3), their outer
    faces held in z and their sides on rollers; the fluid's four sides carry -p n. The net interface force is zero."""
    data = copy.deepcopy(layer())
    data["geometry"]["components"]["cube"]["domain"]["zmax"] = 3
    data["geometry"]["components"]["cube"]["features"][0]["layers"].append(
        {"name": "lid", "thickness": 1, "material": "rubber", "region": "lid"})
    t = {"left": [f"{p} Pa", "0 Pa", "0 Pa"], "right": [f"{-p} Pa", "0 Pa", "0 Pa"],
         "bottom": ["0 Pa", f"{p} Pa", "0 Pa"], "top": ["0 Pa", f"{-p} Pa", "0 Pa"]}
    fsi = data["physics"]["fsi"]
    fsi.update(solid_regions=["block", "lid"], traction=t, symmetry=[], prescribed_velocity={},
               prescribed_displacement={"z0": {"z": "0 m"}, "z1": {"z": "0 m"}, "left": {"x": "0 m"},
                                        "right": {"x": "0 m"}, "bottom": {"y": "0 m"}, "top": {"y": "0 m"}},
               displacement_probes={}, force_boundaries={"lower": ["interface"]})
    return data


def test_l3_the_balance_scales_by_magnitude_where_the_net_force_is_zero(record_property):
    """L3 (registered before the fix): with the fluid at rest between two blocks pressed apart, the net interface
    force is zero, so a scale of the net force turns rounding into a warning. With the sum of nodal magnitudes:
    F1 <= 1e-10, F2 <= 1e-9, F4 <= 1e-8, no W-FSI3D-BALANCE; every interface vertex's u_z within 1e-6 of the
    confined compression (below: (a - 1) z, above: (a - 1) (z - 3)). Before: F2 3.91 and F4 0.809 with the warning."""
    r = solved(two_blocks())
    b = r.balance
    for k in ("F1", "F2_free", "F2_reaction", "F4"):
        record_property(k, b[k])
    s = r.solved
    a = closed_form(0.3)
    nodes, u = np.asarray(s.solid_mesh.nodes), np.asarray(s.solid.displacement)
    iface = np.asarray(s.interface_nodes)
    verts = iface[iface < s.solid_mesh.linear_mesh.num_nodes]
    z = nodes[verts, 2]
    exact = np.where(z < 1.5, (a - 1) * z, (a - 1) * (z - 3))
    error = float(np.max(np.abs(u[verts, 2] - exact)) / abs(a - 1))
    record_property("displacement_error", error)
    assert error <= 1e-6, error
    assert b["F1"] <= 1e-10 and b["F2_free"] <= 1e-9 and b["F2_reaction"] <= 1e-9 and b["F4"] <= 1e-8, b
    assert "W-FSI3D-BALANCE" not in {d.code for d in r.doc.diagnostics}


def thin_layer():
    """The layer example with its block 0.05 m thick under 0.5 m cells: one flat tetrahedron across."""
    data = layer()
    comp = data["geometry"]["components"]["cube"]
    comp["features"][0]["layers"][0]["thickness"] = 0.05
    comp["domain"]["zmax"] = 1.05
    return data


def test_l5_a_thin_solid_warns_by_the_engines_measure_before_the_solve():
    """L5 (registered before the fix): a solid whose cells are flatter than the engine's THIN_CELL_RATIO (4.5) warns
    before the solve, W-FSI3D-THIN-SOLID with the engine's measure (thin_cell_ratio_3d: 8.45 here); the earlier info
    I-FSI3D-THIN-SOLID ("bending is represented") is gone. The layer example (2.65) and the plate example (3.55,
    one tetrahedron across but not flat) do not warn. Before: the info on the thin block and the plate, no warning."""
    def built(data):
        doc = Document.from_dict(data)
        doc.validate()
        fsi3d.build(doc)
        return doc
    thin = built(thin_layer())
    found = [d for d in thin.diagnostics if d.code == "W-FSI3D-THIN-SOLID"]
    assert len(found) == 1 and "8.45" in found[0].message and "4.5" in found[0].message, found
    assert found[0].path == "physics.fsi.solid_regions"
    for data in (thin_layer(), layer(), plate()):
        assert "I-FSI3D-THIN-SOLID" not in {d.code for d in built(data).diagnostics}
    for data in (layer(), plate()):
        assert "W-FSI3D-THIN-SOLID" not in {d.code for d in built(data).diagnostics}
    assert engine.thin_cell_ratio_3d(engine.region_submesh_3d(fsi3d.relabel(
        t3.build(Document.from_dict(thin_layer()))[0], ["block"]), "solid")[0]) > engine.THIN_CELL_RATIO


def test_l5_the_engines_thin_solid_warning_is_carried_as_the_same_code():
    """The engine's own UserWarning on the same solid maps to W-FSI3D-THIN-SOLID once, not to W-FSI3D-ENGINE."""
    doc = Document.from_dict(thin_layer())
    doc.validate()
    import warnings as w
    with w.catch_warnings(record=True) as caught:
        w.simplefilter("always")
        w.warn("the solid has a tetrahedron 8.45 times as long as it is thick (above 4.5): ...", UserWarning)
    fsi3d.carry_warnings(doc, caught)
    assert [d.code for d in doc.diagnostics] == ["W-FSI3D-THIN-SOLID"]


def _strict_exit(tmp_path, label, data):
    import contextlib
    import io
    from simcase.cli import main
    doc = tmp_path / f"{label}.json"
    doc.write_text(json.dumps(data), encoding="utf-8")
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        return main(["run", "--strict", str(doc), "--out", str(tmp_path / f"{label}_out")])


def test_l4_the_run_warnings_fail_strict(tmp_path, monkeypatch):
    """L4 (registered before the fix): `simcase run --strict` exits 3 on W-FSI3D-BALANCE (F1 raised above its bound by
    a patch) and on W-FSI3D-SQUEEZED-CELLS (the engine's threshold patched above the layer's smallest volume ratio),
    as on the other kinds' run warnings; the layer example itself exits 0. Before: 0 for both warnings."""
    assert _strict_exit(tmp_path, "plain", layer()) == 0
    original = fsi3d.interface_balance
    with monkeypatch.context() as m:
        m.setattr(fsi3d, "interface_balance", lambda *a, **k: {**original(*a, **k), "F1": 1e-9})
        assert _strict_exit(tmp_path, "balance", layer()) == 3
    with monkeypatch.context() as m:
        m.setattr(engine, "SQUEEZE_WARNING", 1.01)
        assert _strict_exit(tmp_path, "squeezed", layer()) == 3
        accepted = layer(accept={"W-FSI3D-SQUEEZED-CELLS": "the layer is meant to be squeezed"})
        assert _strict_exit(tmp_path, "accepted", accepted) == 0


def two_chambers():
    """Two fluid chambers, below and above a solid wall layer that separates them."""
    data = layer()
    comp = data["geometry"]["components"]["cube"]
    comp["domain"]["zmax"] = 2.5
    comp["features"][0]["layers"] = [
        {"name": "lower_water", "thickness": 1, "material": "water", "region": "lower_water"},
        {"name": "block", "thickness": 0.5, "material": "rubber", "region": "block"},
        {"name": "water", "thickness": 1, "material": "water", "region": "water"}]
    fsi = data["physics"]["fsi"]
    fsi.update(traction={"z1": ["0 Pa", "0 Pa", "-1000 Pa"], "z0": ["0 Pa", "0 Pa", "1000 Pa"]},
               prescribed_displacement={"left": {"x": "0 m", "z": "0 m"}, "right": {"x": "0 m"},
                                        "bottom": {"y": "0 m"}, "top": {"y": "0 m"}},
               symmetry=[], displacement_probes={})
    fsi["prescribed_velocity"] = {"left": {"x": "0 m/s"}, "right": {"x": "0 m/s"}, "bottom": {"y": "0 m/s"},
                                  "top": {"y": "0 m/s"}}
    return data


def test_l6_a_two_fluid_chambers_are_refused_before_the_solve_with_the_reason(monkeypatch):
    """L6 (a) (registered before the fix): two fluid chambers that a solid wall separates are refused before the solve
    (the 3D flow solver solves one connected fluid mesh), E-CONTRACT at solid_regions naming the parts. Before: the
    flow solver's bare "the mesh must be connected" from inside the engine."""
    monkeypatch.setattr(engine, "solve_fsi_steady_3d", lambda *a, **k: pytest.fail("the engine was called"))
    with pytest.raises(DocumentError) as err:
        solved(two_chambers())
    d = err.value.diagnostics[0]
    assert (d.code, d.path) == ("E-CONTRACT", "physics.fsi.solid_regions"), d
    assert "2 separate parts" in d.message and "connected" in d.message, d.message


def velocity_duct(inlet_first):
    """The duct of L1 shortened to 2 m, driven by an inflow of 0.1 m/s on `left` instead of a traction, its walls
    (`bottom`, `top`, `z1`) no-slip; the inlet written before or after the walls."""
    data = traction_duct()
    data["geometry"]["components"]["c"]["domain"]["xmax"] = 2
    fsi = data["physics"]["fsi"]
    del fsi["traction"]
    walls = {t: ["0 m/s"] * 3 for t in ("bottom", "top", "z1")}
    inlet = {"left": ["0.1 m/s", "0 m/s", "0 m/s"]}
    fsi["prescribed_velocity"] = {**inlet, **walls} if inlet_first else {**walls, **inlet}
    fsi["prescribed_displacement"]["left"] = ["0 m", "0 m", "0 m"]       # the solid's end under the inlet held
    return data


@pytest.mark.slow
def test_l6_b_the_order_of_the_inlet_and_the_walls_does_not_change_the_run():
    """L6 (b) (registered before the fix): at a P2 point two fully prescribed velocity names share, a zero value wins
    whichever name is written first, so a duct with its inlet written before the walls gives the same bytes as with
    the walls first. Before, the name written first won: on this short duct the walls first gave F_x 0.9009 N on
    the interface and the inlet first was refused by the engine (two values at the inlet's corner on the interface);
    on the plate example itself F_x +21.8 % and u_x(A) +20.3 % (1.3164 against 1.0806 N; +21.8 % with the engine
    before its edge-node fix too)."""
    walls, inlet = solved(velocity_duct(False)), solved(velocity_duct(True))
    a, b = engine_arrays(walls.solved), engine_arrays(inlet.solved)
    for name in a:
        assert np.asarray(a[name]).tobytes() == np.asarray(b[name]).tobytes(), name
    assert np.allclose(inlet.forces["interface"], walls.forces["interface"], rtol=1e-12, atol=0)


def test_l6_b_the_order_does_not_change_the_run_on_a_tiny_duct():
    """L6 (b)'s default-run form (the 2 m duct is slow): the velocity duct shortened to 1 m gives the same bytes with
    the inlet written before or after the walls. Before the fix: the walls first ran (F_x 0.4682 N on the
    interface), the inlet first was refused by the engine (two values at the inlet's corner on the interface)."""
    def tiny(inlet_first):
        data = velocity_duct(inlet_first)
        data["geometry"]["components"]["c"]["domain"]["xmax"] = 1
        return data
    a, b = engine_arrays(solved(tiny(False)).solved), engine_arrays(solved(tiny(True)).solved)
    for name in a:
        assert np.asarray(a[name]).tobytes() == np.asarray(b[name]).tobytes(), name


def test_l6_b_two_different_nonzero_velocities_at_shared_points_are_refused(monkeypatch):
    """Two names with different nonzero velocities that meet at P2 points cannot both hold there; refused before
    the solve (E-CONTRACT at the later name), whatever their order."""
    monkeypatch.setattr(engine, "solve_fsi_steady_3d", lambda *a, **k: pytest.fail("the engine was called"))
    for first in ("x0", "y1"):
        data = plate()
        pv = data["physics"]["fsi"]["prescribed_velocity"]
        pv["y1"] = ["0.01 m/s", "0 m/s", "0 m/s"]
        data["physics"]["fsi"]["prescribed_velocity"] = {first: pv[first], **{k: v for k, v in pv.items()
                                                                               if k != first}}
        with pytest.raises(DocumentError) as err:
            solved(data)
        d = err.value.diagnostics[0]
        later = "y1" if first == "x0" else "x0"
        assert (d.code, d.path) == ("E-CONTRACT", f"physics.fsi.prescribed_velocity.{later}"), d
        assert "different nonzero velocities" in d.message, d.message


def test_l6_c_a_force_boundary_without_fluid_faces_is_refused(monkeypatch):
    """L6 (c) (registered before the fix): a force_boundaries name with no face on the fluid side (here the block's
    base z0, a solid face only) is refused before the solve, E-SELECTION-UNKNOWN at its path. Before: the run went on
    and the force was null."""
    monkeypatch.setattr(engine, "solve_fsi_steady_3d", lambda *a, **k: pytest.fail("the engine was called"))
    with pytest.raises(DocumentError) as err:
        solved(layer(force_boundaries={"block": ["interface"], "base": ["z0"]}))
    d = err.value.diagnostics[0]
    assert (d.code, d.path) == ("E-SELECTION-UNKNOWN", "physics.fsi.force_boundaries.base[0]"), d
    assert "no face on the fluid side" in d.message
