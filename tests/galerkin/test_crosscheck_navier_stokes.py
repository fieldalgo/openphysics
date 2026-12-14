# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.navier_stokes against stored scikit-fem Taylor–Hood values (same mesh, same discretization).

The record is an independent scikit-fem 12.0.2 Taylor–Hood P2–P1 Newton solve of the lid-driven cavity at
Re = 100 (rho = 1, mu = 0.01, lid speed 1 along +x at y = 1 with the two lid corners at rest, f = 0,
zero-mean pressure), computed blind from the written case definition. The mesh is checked first through its
canonical SHA-256 (each triangle's vertices sorted by (x, y), triangles sorted by those six values, (T, 6)
float64); values are compared at coordinate keys rounded to 1e-12.

Threshold, registered before the comparison: for each metric (velocity at every P2 location, vertex
pressure; max |difference| / max |stored|), max(1e-10, 10 (floor of this engine + floor of the stored
solve)). The floors were measured on each side before the values were compared, as the largest metric over
20 random renumberings, the pressure block scaled by mu and Jacobi scaling of the saddle system: this
engine 1.11e-15 (velocity) and 2.45e-16 (pressure); the stored solve 2.0e-15 and 9.5e-16 (recorded in its
reference self-check). Both thresholds are therefore 1e-10.
"""
import hashlib
from pathlib import Path

import numpy as np

import crosscheck
import stokes_cases as cases
from reference_loader import load_reference
from galerkin.navier_stokes import solve_navier_stokes

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
FLOORS = {"velocity": (1.11e-15, 2.0e-15), "pressure": (2.45e-16, 9.5e-16)}     # (this engine, the stored solve)


def canonical_sha256(mesh):
    keyed = np.array([sorted(map(tuple, tri)) for tri in mesh.nodes[mesh.triangles]], dtype=float).reshape(-1, 6)
    keyed = keyed[np.lexsort(keyed.T[::-1])]
    return hashlib.sha256(np.ascontiguousarray(keyed, "<f8").tobytes()).hexdigest()


def _rows(points, values):
    keys = np.round(points, 12)
    rows = np.concatenate([keys, values.reshape(len(points), -1)], axis=1)
    return rows[np.lexsort((rows[:, 1], rows[:, 0]))]


def _threshold(name):
    return max(1e-10, 10 * sum(FLOORS[name]))


def test_stored_skfem_cavity_re100(record_property):
    ref = load_reference(HERE / "navier_stokes_cavity_re100.json")
    record, inputs = ref.record, ref.inputs
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_navier_stokes.py"]
    mesh = cases.box_mesh(1.0, 1.0, inputs["mesh"]["n"], inputs["mesh"]["n"])
    assert canonical_sha256(mesh) == inputs["mesh"]["canonical_sha256"]
    assert (float(inputs["rho"]), float(inputs["mu"]), float(inputs["lid_velocity"])) == (1.0, 0.01, 1.0)
    lid = lambda x, y: np.stack([np.where((x > 0) & (x < 1), 1.0, 0.0), 0 * x], axis=-1)      # noqa: E731
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        result = solve_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=0.01, prescribed_velocity={
            "left": (0.0, 0.0), "right": (0.0, 0.0), "bottom": (0.0, 0.0), "top": lid})
    ours_u = _rows(cases.p2_points(mesh, result.edges), result.velocity)
    ours_p = _rows(mesh.nodes, result.pressure)
    stored_u, stored_p = np.asarray(ref.arrays["velocity"]), np.asarray(ref.arrays["pressure"])
    assert np.array_equal(ours_u[:, :2], stored_u[:, :2]) and np.array_equal(ours_p[:, :2], stored_p[:, :2])
    observables = [
        crosscheck.observable("velocity", "m/s", "max |difference| / max |stored|",
                              crosscheck.relative_difference(ours_u[:, 2:], stored_u[:, 2:]), _threshold("velocity")),
        crosscheck.observable("pressure", "Pa", "max |difference| / max |stored|",
                              crosscheck.relative_difference(ours_p[:, 2], stored_p[:, 2]), _threshold("pressure"))]
    out = crosscheck.make_record(
        case=record["case"], physics=record["physics"], api="galerkin.navier_stokes.solve_navier_stokes",
        discretization="Taylor–Hood P2–P1, Picard then Newton, the same 16 x 16 mesh", tool="scikit-fem",
        tool_discretization=record["references"][0]["discretization"], matched=record["matched"],
        not_matched=record["not_matched"], observables=observables,
        analytical_acceptance="tests/galerkin/test_navier_stokes_solver.py", stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
    record_property("stored_navier_stokes_cavity", {o["name"]: o["value"] for o in observables})
    for observable in observables:
        assert observable["passed"], observable
