# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.stokes3d against stored scikit-fem Taylor-Hood values (same meshes, data and quadrature).

The record is an independent scikit-fem P2-P1 solve, computed blind from the written definitions, of the duct
(square duct Poiseuille, n = 4), the manufactured 3D flow (n = 4, mu = 1) and the extruded plane Poiseuille
(4, 2, 1). The meshes are checked first by the SHA-256 of their node (<f8), tetrahedron (<i8), P2 edge (<i8) and
traction-face (<i8) arrays; values are matched at coordinate keys rounded to 1e-12. Threshold, fixed before the
comparison from both sides' rounding floors: max |difference| <= 1e-10 of the field's max |stored value|, per
case and field (velocity at every P2 node, pressure at every vertex).
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

import crosscheck
import test_stokes3d as cases
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.stokes3d import solve_stokes_3d
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
TRACTION_TAGS = {"duct": ("x0", "x1"), "manufactured": ("z1",), "extruded": ("x0", "x1")}


def _sha(array, dtype):
    return hashlib.sha256(np.ascontiguousarray(array, dtype).tobytes()).hexdigest()


def _mesh(case):
    if case == "duct":
        return cases.duct_mesh(4, 1.0)
    if case == "manufactured":
        return cases.cube(4)
    return box_mesh(2.0, 1.0, 0.5, 4, 2, 1)


def _solve(case, mesh):
    if case == "duct":
        return solve_stokes_3d(mesh, dynamic_viscosity=1.0, prescribed_velocity=cases.DUCT_WALLS,
                               traction=cases.duct_traction(1.0))
    if case == "manufactured":
        velocity, _, _, force, traction_z1, *_ = cases.manufactured(lambda x: np.ones(len(x)))
        return solve_stokes_3d(mesh, dynamic_viscosity=1.0,
                               prescribed_velocity={tag: velocity for tag in cases.MANUFACTURED_WALLS},
                               traction={"z1": traction_z1}, body_force_density=force)
    walls = {"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
    return solve_stokes_3d(mesh, dynamic_viscosity=1.0, prescribed_velocity=walls,
                           traction={"x0": cases._plane_traction(-1), "x1": cases._plane_traction(+1)})


def _keyed(points, values):
    keys = np.round(points, 12)
    order = np.lexsort(keys.T[::-1])
    return keys[order], np.asarray(values)[order]


@pytest.mark.parametrize("case", ["duct", "manufactured", "extruded"])
def test_stored_skfem_stokes3d(case, record_property):
    ref = load_reference(HERE / "stokes3d_taylor_hood.json")
    record = ref.record
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_stokes3d.py"]
    hashes = record["inputs"]["mesh_hashes"][case]
    mesh = _mesh(case)
    quad = QuadraticMesh3D(mesh)
    assert _sha(mesh.nodes, "<f8") == hashes["nodes"]
    assert _sha(mesh.tets, "<i8") == hashes["tets"]
    assert _sha(quad.edges, "<i8") == hashes["edges"]
    for tag in TRACTION_TAGS[case]:
        assert _sha(mesh.tagged_faces[tag], "<i8") == hashes[f"faces_{tag}"]
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        result = _solve(case, mesh)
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
        case=record["case"], physics=record["physics"], api="galerkin.stokes3d.solve_stokes_3d",
        discretization=f"Taylor-Hood P2-P1 tetrahedra, the registered {case} mesh", tool="scikit-fem",
        tool_discretization=record["references"][0]["discretization"], matched=record["matched"],
        not_matched=record["not_matched"], observables=observables,
        analytical_acceptance="tests/galerkin/test_stokes3d.py", stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
    record_property(f"stored_stokes3d_{case}", {o["name"]: o["value"] for o in observables})
    for observable in observables:
        assert observable["passed"], observable
