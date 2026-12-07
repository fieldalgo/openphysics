# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.stokes against stored scikit-fem Taylor–Hood values (same mesh, same discretization).

The records are an independent scikit-fem 12.0.2 Taylor–Hood P2–P1 solve in the symmetric-gradient
form, computed blind from the written case definitions: S3 (the manufactured flow, n = 16) and the
lid-driven cavity (mu = 1, lid speed 1 along +x at y = 1, the two lid corners at rest, f = 0), both
with zero-mean pressure. The mesh is checked first through its canonical SHA-256 (each triangle's
vertices sorted by (x, y), triangles sorted by those six values, (T, 6) float64), so the node and
triangle numbering may differ; values are compared at coordinate keys rounded to 1e-12. Threshold,
fixed before the comparison: maximum relative difference <= 1e-10 for velocity (every P2 location)
and pressure (vertices).
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

import crosscheck
import stokes_cases as cases
from reference_loader import load_reference
from galerkin.stokes import solve_stokes

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
WALLS = ("left", "right", "bottom", "top")


def canonical_sha256(mesh):
    keyed = np.array([sorted(map(tuple, tri)) for tri in mesh.nodes[mesh.triangles]], dtype=float).reshape(-1, 6)
    keyed = keyed[np.lexsort(keyed.T[::-1])]
    return hashlib.sha256(np.ascontiguousarray(keyed, "<f8").tobytes()).hexdigest()


def _rows(points, values):
    keys = np.round(points, 12)
    rows = np.concatenate([keys, values.reshape(len(points), -1)], axis=1)
    return rows[np.lexsort((rows[:, 1], rows[:, 0]))]


def _solve(case, mesh):
    if case == "S3":
        return solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity={t: (0.0, 0.0) for t in WALLS},
                            body_force_density=cases.s3_force())
    lid = lambda x, y: np.stack([np.where((x > 0) & (x < 1), 1.0, 0.0), 0 * x], axis=-1)      # noqa: E731
    return solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity={"left": (0.0, 0.0), "right": (0.0, 0.0),
                                                                          "bottom": (0.0, 0.0), "top": lid})


def _record(case):
    if case == "S3":
        return load_reference(HERE / "stokes_s3.json")
    return load_reference(HERE / "stokes_cavity.json")


@pytest.mark.parametrize("case", ["S3", "cavity"])
def test_stored_skfem_taylor_hood(case, record_property):
    ref = _record(case)
    record, inputs = ref.record, ref.inputs
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_stokes.py"]
    mesh = cases.box_mesh(1.0, 1.0, inputs["mesh"]["n"], inputs["mesh"]["n"])
    assert canonical_sha256(mesh) == inputs["mesh"]["canonical_sha256"]
    assert float(inputs["mu"]) == 1.0
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        result = _solve(case, mesh)
    points = cases.p2_points(mesh, result.edges)
    ours_u = _rows(points, result.velocity)
    ours_p = _rows(mesh.nodes, result.pressure)
    stored_u, stored_p = np.asarray(ref.arrays["velocity"]), np.asarray(ref.arrays["pressure"])
    assert np.array_equal(ours_u[:, :2], stored_u[:, :2]) and np.array_equal(ours_p[:, :2], stored_p[:, :2])
    observables = [
        crosscheck.observable("velocity", "m/s", "max |difference| / max |stored|",
                              crosscheck.relative_difference(ours_u[:, 2:], stored_u[:, 2:]), 1e-10),
        crosscheck.observable("pressure", "Pa", "max |difference| / max |stored|",
                              crosscheck.relative_difference(ours_p[:, 2], stored_p[:, 2]), 1e-10)]
    out = crosscheck.make_record(
        case=record["case"], physics=record["physics"], api="galerkin.stokes.solve_stokes",
        discretization="Taylor–Hood P2–P1, the same 16 x 16 mesh", tool="scikit-fem",
        tool_discretization=record["references"][0]["discretization"], matched=record["matched"],
        not_matched=record["not_matched"], observables=observables,
        analytical_acceptance="tests/galerkin/test_stokes_solver.py", stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
    record_property(f"stored_stokes_{case}", {o["name"]: o["value"] for o in observables})
    for observable in observables:
        assert observable["passed"], observable
