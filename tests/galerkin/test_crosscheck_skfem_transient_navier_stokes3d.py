# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.transient_navier_stokes3d against stored scikit-fem Taylor-Hood values (W8, registered 2026-12-15).

The record is an independent scikit-fem P2-P1 solve of an impulsively started smooth-lid cavity, written by a
separate agent from the case definition alone. Its first run (committed before this solver existed) used a
quadrature that under-integrates the degree-5 convection term, and the registered comparison against it was not met
(velocity 4.28e-4, pressure 9.97e-4; record failed_or_discarded). The stored values are that agent's post-hoc rerun
with an exact rule (scikit-fem intorder 6), and this comparison is post hoc. Case: the unit cube, box_mesh n = 4
with the centroid split on all six faces; lid u = (16 x (1 - x) z (1 - z), 0, 0) on y1 for t > 0, no-slip elsewhere,
zero-mean pressure; mu = 0.01, rho = 1 (Re 100), u(0) = 0; dt = 0.05, 20 steps (backward Euler, then BDF2); Newton
to a normalized residual of 1e-12 on both sides (set here by monkeypatch: the public default 1e-10 is unchanged).
The mesh is checked first by the SHA-256 of its node (<f8) and tetrahedron (<i8) arrays; values are matched at
coordinate keys rounded to 1e-12. Threshold, registered before the comparison: max |difference| <= max(1e-10, 10 x
(engine floor + independent floor)) = 1e-10 of the field's max |stored value| (velocity at every P2 node and
pressure at every vertex, t = 1); the floors are 6.4e-16 / 2.0e-15 (engine) and 5.6e-16 / 3.2e-15 (scikit-fem).
"""
import hashlib
from pathlib import Path

import numpy as np

import crosscheck
import galerkin.transient_navier_stokes3d as tns3d
from galerkin.mesh3d import box_mesh
from galerkin.transient_navier_stokes3d import solve_transient_navier_stokes_3d
from reference_loader import load_reference
from test_stokes3d import split_locked

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
TAGS = ("x0", "x1", "y0", "y1", "z0", "z1")
THRESHOLD = 1e-10


def _sha(array, dtype):
    return hashlib.sha256(np.ascontiguousarray(array, dtype).tobytes()).hexdigest()


def _keyed(points, values):
    keys = np.round(points, 12)
    order = np.lexsort(keys.T[::-1])
    return keys[order], np.asarray(values)[order]


def _lid(x, t):
    out = np.zeros((len(x), 3))
    out[:, 0] = 16*x[:, 0]*(1 - x[:, 0])*x[:, 2]*(1 - x[:, 2])
    return out


def test_stored_skfem_impulsively_started_lid_cavity(monkeypatch, record_property):
    ref = load_reference(HERE / "transient_navier_stokes3d_lid_cavity.json")
    record = ref.record
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_transient_navier_stokes3d.py"]
    mesh = split_locked(box_mesh(1.0, 1.0, 1.0, 4, 4, 4), TAGS)
    hashes = record["inputs"]["mesh_hashes"]
    assert _sha(mesh.nodes, "<f8") == hashes["nodes"] and _sha(mesh.tets, "<i8") == hashes["tets"]
    monkeypatch.setattr(tns3d, "_TOLERANCE", 1e-12)                  # the registered comparison run
    walls = {tag: (0.0, 0.0, 0.0) for tag in TAGS if tag != "y1"}
    walls["y1"] = _lid
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        result = solve_transient_navier_stokes_3d(
            mesh, mass_density=1.0, dynamic_viscosity=0.01, time=np.linspace(0.0, 1.0, 21),
            initial_velocity=lambda x: np.zeros((len(x), 3)), prescribed_velocity=walls)
    assert max(result.newton_residuals) <= 1e-12
    vp, vv = _keyed(result.mesh.nodes, result.velocity[-1])
    pp, pv = _keyed(result.mesh.linear_mesh.nodes, result.pressure[-1])
    stored = {name: np.asarray(ref.arrays[f"xc_{name}"]) for name in
              ("velocity_points", "velocity", "pressure_points", "pressure")}
    assert np.array_equal(vp, stored["velocity_points"]) and np.array_equal(pp, stored["pressure_points"])
    observables = [
        crosscheck.observable("velocity", "m/s", "max |difference| / max |stored|",
                              crosscheck.relative_difference(vv, stored["velocity"]), THRESHOLD),
        crosscheck.observable("pressure", "Pa", "max |difference| / max |stored|",
                              crosscheck.relative_difference(pv, stored["pressure"]), THRESHOLD)]
    out = crosscheck.make_record(
        case=record["case"], physics=record["physics"],
        api="galerkin.transient_navier_stokes3d.solve_transient_navier_stokes_3d",
        discretization="Taylor-Hood P2-P1 tetrahedra, BDF2 after one backward Euler step, the registered mesh",
        tool="scikit-fem", tool_discretization=record["references"][0]["discretization"], matched=record["matched"],
        not_matched=record["not_matched"], observables=observables,
        analytical_acceptance="tests/galerkin/test_transient_navier_stokes3d.py", stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
    record_property("w8", {**{o["name"]: o["value"] for o in observables},
                           "newton_residuals": result.newton_residuals})
    for observable in observables:
        assert observable["passed"], observable
