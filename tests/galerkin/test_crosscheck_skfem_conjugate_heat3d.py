# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.conjugate_heat3d against stored values of an independent scikit-fem 12.0.2 solution (V5).

The record is a blind scikit-fem solve of the same discretization, written from the case definition alone and
stored before this engine computed the case: box_mesh(2, 1, 1, 8, 4, 4) (checked by its canonical SHA-256), solid
below z = 0.25 (k 20, rho_c 0, Q 2e5 W/m^3), fluid above (k 0.6, rho_c 4.18e6), the velocity of
psi = U [F(z) + 0.3 x (2 - x) g(z)] times 1 + 0.5 sin(pi y) (U = 2e-5 m/s) at the P2 nodes, 300 K on the fluid
inlet, convection 50 W/(m^2 K) to 290 K under the solid; P1 and P2, without and with SUPG (cell Peclet number up to
26). Values are compared at coordinate keys rounded to 1e-12.

Threshold, registered before the comparison: max |difference| / (T_max - T_min) <= 1e-9 for every variant. The
stored solve's rounding floor (eight random renumberings) is at most 8.6e-15.
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

import conjugate_heat3d_cases as cases
from reference_loader import load_reference
from galerkin.conjugate_heat3d import solve_conjugate_heat_3d
from galerkin.mesh3d import box_mesh

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
THRESHOLD = 1e-9
U = 2e-5


def canonical_sha256(mesh):
    keyed = np.array([sorted(map(tuple, tet)) for tet in mesh.nodes[mesh.tets]], dtype=float).reshape(-1, 12)
    keyed = keyed[np.lexsort(keyed.T[::-1])]
    return hashlib.sha256(np.ascontiguousarray(keyed, "<f8").tobytes()).hexdigest()


def velocity_at(points):
    """m(y) (d psi/dz, 0, -d psi/dx), zero at z <= 0.25."""
    x, y, z = points[:, 0], points[:, 1], points[:, 2]
    s = z - 0.25
    f_prime = 4 * s * (1 - z) / 0.75**2
    g = s**2 * (1 - z)**2 / 0.75**4
    g_prime = (2 * s * (1 - z)**2 - 2 * s**2 * (1 - z)) / 0.75**4
    m = 1 + 0.5 * np.sin(np.pi * y)
    u = m * U * (f_prime + 0.3 * x * (2 - x) * g_prime)
    w = -m * U * 0.3 * (2 - 2 * x) * g
    fluid = z > 0.25
    return np.column_stack([np.where(fluid, u, 0.0), 0 * x, np.where(fluid, w, 0.0)])


def v5_mesh():
    mesh = cases.with_regions(box_mesh(2.0, 1.0, 1.0, 8, 4, 4), lambda c: c[:, 2] < 0.25)
    tol = 1e-12
    return cases.retag(mesh, {"inlet": lambda c: (np.abs(c[:, 0]) < tol) & (c[:, 2] > 0.25),
                              "bottom": lambda c: np.abs(c[:, 2]) < tol})


def _rows(points, values):
    keys = np.round(points, 12)
    rows = np.column_stack([keys, values])
    return rows[np.lexsort((rows[:, 2], rows[:, 1], rows[:, 0]))]


@pytest.fixture(scope="module")
def stored():
    return load_reference(HERE / "conjugate_heat3d_v5.json")


def test_the_record_and_mesh(stored):
    assert stored.record["comparison"] == "same-discretization"
    assert stored.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_conjugate_heat3d.py"]
    assert canonical_sha256(v5_mesh()) == stored.inputs["mesh"]["canonical_sha256"]


@pytest.mark.parametrize("order,stabilization", [(1, "none"), (1, "supg"), (2, "none"), (2, "supg")])
def test_temperatures_equal_scikit_fem_s(stored, order, stabilization):
    mesh = v5_mesh()
    points = cases.dof_coordinates(mesh, 2)
    result = solve_conjugate_heat_3d(
        mesh, thermal_conductivity={"solid": 20.0, "fluid": 0.6},
        volumetric_heat_capacity={"solid": 0.0, "fluid": 4.18e6}, prescribed_velocity=velocity_at(points),
        prescribed_temperature={"inlet": 300.0}, heat_source_density={"solid": 2e5, "fluid": 0.0},
        convection={"bottom": (50.0, 290.0)}, element_order=order, stabilization=stabilization)
    ours = _rows(cases.dof_coordinates(mesh, order), result.temperature)
    reference = np.asarray(stored.arrays[f"temperature_p{order}_{stabilization}"])
    assert np.array_equal(ours[:, :3], reference[:, :3])
    difference = float(np.max(np.abs(ours[:, 3] - reference[:, 3]))) / float(np.ptp(reference[:, 3]))
    assert difference <= THRESHOLD, difference
    assert cases.balance_ok(result)
