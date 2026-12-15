# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Axisymmetric galerkin.stokes and galerkin.navier_stokes against stored scikit-fem Taylor–Hood values.

The record is an independent scikit-fem 12.0.2 Taylor–Hood P2–P1 solve of the sphere case A4 (a uniform stream
U = 1 along +z past a sphere a = 1 inside an outer sphere R = 5) on sphere_mesh(8, 16), computed blind in the
retry of the comparison: both sides used the registered hoop rule (a 12 x 12 Gauss-Legendre Duffy rule on every
triangle, collapsed at its first vertex in (r, z) order), the exact Stokes velocity at the outer P2 nodes, u = 0
on the sphere, u_r = 0 on the axis and a zero mean of p in the 2 pi r measure. The mesh is checked first through
its canonical SHA-256; values are compared at (r, z) keys rounded to 1e-12. Threshold, fixed from both
round-off floors before the comparison: 1e-10 for every quantity, max |difference| / max |stored| for velocity
(every P2 location) and pressure (vertices), relative difference for the drag F_z = -reaction_force["sphere"]
(the fluid's +z force on the sphere) and for u_z on the axis at z = +1.5 and -1.5.

On macOS and Windows libm's sin and cos can change the last bits of the mesh nodes, and so the canonical
SHA-256 and the rounded keys. There the hash and the exact key equality are replaced by: the same rows (the
builder's connectivity is integer and fixed), and every (r, z) key within 1e-12 of the stored one, one step of
the record's own 1e-12 rounding grid (a sub-grid difference moves a rounded key by at most one step). Linux
keeps both; the 1e-10 threshold is unchanged.
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

import axisymmetric_stokes_cases as ac
from platform_values import ON_LINUX
import stokes_cases as sc
from reference_loader import load_reference
from galerkin.navier_stokes import solve_navier_stokes
from galerkin.stokes import solve_stokes

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
THRESHOLD = 1e-10
KEY_GRID = 1e-12        # the record rounds (r, z) to 1e-12


def _canonical_sha256(mesh):
    keyed = np.array([sorted(map(tuple, tri)) for tri in mesh.nodes[mesh.triangles]], dtype=float).reshape(-1, 6)
    keyed = keyed[np.lexsort(keyed.T[::-1])]
    return hashlib.sha256(np.ascontiguousarray(keyed, "<f8").tobytes()).hexdigest()


def _rows(points, values):
    rows = np.concatenate([np.round(points, 12), np.asarray(values).reshape(len(points), -1)], axis=1)
    return rows[np.lexsort((rows[:, 1], rows[:, 0]))]


def _solve(case, mesh, inputs):
    u_exact, _grad, _p = ac.stokes_sphere()
    prescribed = {"sphere": (0.0, 0.0), "outer": u_exact}
    mu = float(inputs["cases"][case]["mu"])
    if case == "stokes":
        return solve_stokes(mesh, dynamic_viscosity=mu, prescribed_velocity=prescribed,
                            coordinate_system="axisymmetric")
    return solve_navier_stokes(mesh, mass_density=float(inputs["cases"][case]["rho"]), dynamic_viscosity=mu,
                               prescribed_velocity=prescribed, coordinate_system="axisymmetric")


@pytest.mark.parametrize("case", ["stokes", "navier_stokes"])
def test_a4_blind_retry_matches_stored_values(case, record_property):
    ref = load_reference(HERE / "axisymmetric_stokes_a4_blind_retry.json")
    record, inputs, arrays = ref.record, ref.inputs, ref.arrays
    assert record["comparison"] == "same-discretization"
    assert float(inputs["comparison_threshold"]) == THRESHOLD and int(inputs["fz_sign_convention"]) == 1
    mesh = ac.sphere_mesh(8, 16)
    if ON_LINUX:
        assert _canonical_sha256(mesh) == inputs["mesh"]["canonical_sha256"]
    result = _solve(case, mesh, inputs)
    ours_u = _rows(sc.p2_points(mesh, result.edges), result.velocity)
    ours_p = _rows(mesh.nodes, result.pressure)
    stored_u, stored_p = np.asarray(arrays[f"{case}_velocity"]), np.asarray(arrays[f"{case}_pressure"])
    if ON_LINUX:
        assert np.array_equal(ours_u[:, :2], stored_u[:, :2]) and np.array_equal(ours_p[:, :2], stored_p[:, :2])
    else:
        assert ours_u.shape == stored_u.shape and ours_p.shape == stored_p.shape
        keys = max(float(np.max(np.abs(ours_u[:, :2] - stored_u[:, :2]))),
                   float(np.max(np.abs(ours_p[:, :2] - stored_p[:, :2]))))
        record_property(f"a4_key_difference_{case}", keys)
        assert keys <= KEY_GRID, keys
    rel = lambda a, b: float(np.max(np.abs(a - b)) / np.max(np.abs(b)))                    # noqa: E731
    axis = {z: ours_u[(ours_u[:, 0] == 0.0) & (ours_u[:, 1] == z)][0, 3] for z in (1.5, -1.5)}
    stored_axis = np.asarray(arrays[f"{case}_uz_axis"])
    stored_fz = float(np.asarray(arrays[f"{case}_fz"]).reshape(-1)[0])
    drag = -result.reaction_force["sphere"]
    measured = {"velocity": rel(ours_u[:, 2:], stored_u[:, 2:]), "pressure": rel(ours_p[:, 2], stored_p[:, 2]),
                "F_z": abs(drag - stored_fz) / abs(stored_fz),
                "axis u_z": max(abs(axis[z] - s) / abs(s) for z, s in zip((1.5, -1.5), stored_axis))}
    record_property(f"a4_blind_retry_{case}", measured)
    for name, value in measured.items():
        assert value <= THRESHOLD, (name, value)
