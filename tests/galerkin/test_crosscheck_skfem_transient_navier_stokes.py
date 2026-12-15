# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.transient_navier_stokes against stored scikit-fem values (same mesh, same discretization).

The record is an independent scikit-fem Taylor–Hood P2–P1 solve of the impulsively started lid-driven cavity at
Re = 100 (rho = 1, mu = 0.01, u = 0 at t = 0, lid speed 1 along +x at y = 1 for t > 0 with the two lid corners at
rest), 20 steps of 0.05 s (backward Euler, then BDF2), Newton to a normalized residual of 1e-12, zero-mean
pressure, computed blind from the written case definition. The mesh is checked first through its canonical
SHA-256; values at t = 1 are compared at coordinate keys rounded to 1e-12, keys matched before values.

Threshold, registered before the comparison: max(1e-10, 10 (floor of this engine + floor of the stored solve)) per
metric (velocity at every P2 location, vertex pressure; max |difference| / max |stored|). The floors, measured on
each side before the values were compared over 20 renumberings, the pressure block scaled by mu and Jacobi
scaling, are far below 1e-11, so the threshold is 1e-10. As registered for this comparison, the Newton tolerance
is 1e-12 with at most 20 solves per step (module constants set here; the public defaults are 1e-10 and 10).
"""
import hashlib
from pathlib import Path

import numpy as np

import crosscheck
import stokes_cases as cases
from reference_loader import load_reference
import galerkin.transient_navier_stokes as tns

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"


def canonical_sha256(mesh):
    keyed = np.array([sorted(map(tuple, tri)) for tri in mesh.nodes[mesh.triangles]], dtype=float).reshape(-1, 6)
    keyed = keyed[np.lexsort(keyed.T[::-1])]
    return hashlib.sha256(np.ascontiguousarray(keyed, "<f8").tobytes()).hexdigest()


def _rows(points, values):
    keys = np.round(points, 12)
    rows = np.concatenate([keys, np.asarray(values).reshape(len(points), -1)], axis=1)
    return rows[np.lexsort((rows[:, 1], rows[:, 0]))]


def test_stored_skfem_impulsively_started_cavity(monkeypatch, record_property):
    ref = load_reference(HERE / "transient_navier_stokes_cavity_re100_t1.json")
    record = ref.record
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_transient_navier_stokes.py"]
    mesh = cases.box_mesh(1.0, 1.0, 16, 16)
    assert canonical_sha256(mesh) in record["inputs"]["mesh"]
    monkeypatch.setattr(tns, "_TOLERANCE", 1e-12)
    monkeypatch.setattr(tns, "_NEWTON_STEPS", 20)
    lid = lambda x, y, t: np.stack([np.where((x > 0) & (x < 1), 1.0, 0.0), 0 * x], axis=-1)     # noqa: E731
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        result = tns.solve_transient_navier_stokes(
            mesh, mass_density=1.0, dynamic_viscosity=0.01, time=np.linspace(0.0, 1.0, 21),
            initial_velocity=lambda x, y: np.zeros(np.shape(x) + (2,)),
            prescribed_velocity={"left": (0.0, 0.0), "right": (0.0, 0.0), "bottom": (0.0, 0.0), "top": lid})
    assert max(result.newton_residuals) <= 1e-12
    ours_u = _rows(cases.p2_points(mesh, result.edges), result.velocity[-1])
    ours_p = _rows(mesh.nodes, result.pressure[-1])
    stored_u = _rows(np.asarray(ref.arrays["velocity_points"]), np.asarray(ref.arrays["velocity"]))
    stored_p = _rows(np.asarray(ref.arrays["pressure_points"]), np.asarray(ref.arrays["pressure"]))
    assert np.array_equal(ours_u[:, :2], stored_u[:, :2]) and np.array_equal(ours_p[:, :2], stored_p[:, :2])
    observables = [
        crosscheck.observable("velocity", "m/s", "max |difference| / max |stored|",
                              crosscheck.relative_difference(ours_u[:, 2:], stored_u[:, 2:]), 1e-10),
        crosscheck.observable("pressure", "Pa", "max |difference| / max |stored|",
                              crosscheck.relative_difference(ours_p[:, 2], stored_p[:, 2]), 1e-10)]
    out = crosscheck.make_record(
        case=record["case"], physics=record["physics"], api="galerkin.transient_navier_stokes.solve_transient_navier_stokes",
        discretization="Taylor–Hood P2–P1, BDF2 after one backward Euler step, Newton to 1e-12, the same 16 x 16 mesh",
        tool="scikit-fem", tool_discretization=record["references"][0]["discretization"], matched=record["matched"],
        not_matched=record["not_matched"], observables=observables,
        analytical_acceptance="tests/galerkin/test_transient_navier_stokes_solver.py", stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
    record_property("stored_transient_navier_stokes_cavity", {o["name"]: o["value"] for o in observables})
    for observable in observables:
        assert observable["passed"], observable
