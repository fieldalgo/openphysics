# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.navier_stokes3d against stored scikit-fem Taylor-Hood values (same meshes and boundary data).

The record is an independent scikit-fem P2-P1 Navier-Stokes solve, committed before this solver existed, of two
cases without body force or traction data (so quadrature cannot differ): developing flow in a square duct
(box 2 x 1 x 1, (8, 4, 4), inflow u = (16 y (1 - y) z (1 - z), 0, 0) on x0, no-slip walls, traction-free x1,
mu = 0.02, rho = 1, Re 50) and a smooth-lid cavity (unit cube, n = 6, lid u = (16 x (1 - x) z (1 - z), 0, 0) on
y1, no-slip elsewhere, zero-mean pressure, mu = 0.01, rho = 1, Re 100). The meshes are checked first by the
SHA-256 of their node (<f8), tetrahedron (<i8), P2 edge (<i8) and outlet-face (<i8) arrays; values are matched at
coordinate keys rounded to 1e-12. Threshold, registered before the comparison: max |difference| <= 1e-10 of the
field's max |stored value|, per case and field (velocity at every P2 node, pressure at every vertex).
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

import crosscheck
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from reference_loader import load_reference
from test_navier_stokes3d import case_mesh, solve_case

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"


def _sha(array, dtype):
    return hashlib.sha256(np.ascontiguousarray(array, dtype).tobytes()).hexdigest()


def _keyed(points, values):
    keys = np.round(points, 12)
    order = np.lexsort(keys.T[::-1])
    return keys[order], np.asarray(values)[order]


@pytest.mark.parametrize("case", ["developing_duct", "lid_cavity"])
def test_stored_skfem_navier_stokes3d(case, record_property):
    ref = load_reference(HERE / "navier_stokes3d_taylor_hood.json")
    record = ref.record
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_navier_stokes3d.py"]
    hashes = record["inputs"]["mesh_hashes"][case]
    mesh = case_mesh(case)
    quad = QuadraticMesh3D(mesh)
    assert _sha(mesh.nodes, "<f8") == hashes["nodes"]
    assert _sha(mesh.tets, "<i8") == hashes["tets"]
    assert _sha(quad.edges, "<i8") == hashes["edges"]
    if case == "developing_duct":
        assert _sha(mesh.tagged_faces["x1"], "<i8") == hashes["faces_x1"]
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        result = solve_case(case, mesh)
    vp, vv = _keyed(result.mesh.nodes, result.velocity)
    pp, pv = _keyed(result.mesh.linear_mesh.nodes, result.pressure)
    stored = {name: np.asarray(ref.arrays[f"{case}_{name}"]) for name in
              ("velocity_points", "velocity", "pressure_points", "pressure")}
    assert np.array_equal(vp, stored["velocity_points"]) and np.array_equal(pp, stored["pressure_points"])
    observables = [
        crosscheck.observable("velocity", "m/s", "max |difference| / max |stored|",
                              crosscheck.relative_difference(vv, stored["velocity"]), 1e-10),
        crosscheck.observable("pressure", "Pa", "max |difference| / max |stored|",
                              crosscheck.relative_difference(pv, stored["pressure"]), 1e-10)]
    out = crosscheck.make_record(
        case=record["case"], physics=record["physics"], api="galerkin.navier_stokes3d.solve_navier_stokes_3d",
        discretization=f"Taylor-Hood P2-P1 tetrahedra, the registered {case} mesh", tool="scikit-fem",
        tool_discretization=record["references"][0]["discretization"], matched=record["matched"],
        not_matched=record["not_matched"], observables=observables,
        analytical_acceptance="tests/galerkin/test_navier_stokes3d.py", stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
    record_property(f"stored_navier_stokes3d_{case}",
                    {**{o["name"]: o["value"] for o in observables}, "history": result.newton_residuals})
    for observable in observables:
        assert observable["passed"], observable
