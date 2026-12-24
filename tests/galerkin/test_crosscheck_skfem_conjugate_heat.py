# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.conjugate_heat against stored values of an independent scikit-fem 12.0.2 solution (V5).

The record is a blind scikit-fem solve of the same discretization, written from the case definition alone and
stored before this engine computed the case: domain [0, 2] x [0, 1] m on rectangle_mesh(2, 1, 24, 12) (checked
by its canonical SHA-256), solid below y = 0.25 (k 20, rho_c 0, Q 2e5 W/m^3), fluid above (k 0.6, rho_c 4.18e6),
the velocity of psi = U [F(y) + 0.3 x (2 - x) g(y)] (U = 2e-5 m/s) at the P2 dofs, 300 K on the fluid inlet,
convection 50 W/(m^2 K) to 290 K under the solid; P1 and P2, without and with SUPG. Values are compared at
coordinate keys rounded to 1e-12.

Threshold, registered before the comparison: max |difference| / (T_max - T_min) <= 1e-9 for every variant.
The stored solve's rounding floor (random renumberings) is at most 2.8e-14.
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

import conjugate_heat_cases as cases
from reference_loader import load_reference
from galerkin.conjugate_heat import solve_conjugate_heat
from galerkin.mesh import Mesh, rectangle_mesh

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
THRESHOLD = 1e-9
U = 2e-5


def canonical_sha256(mesh):
    keyed = np.array([sorted(map(tuple, tri)) for tri in mesh.nodes[mesh.triangles]], dtype=float).reshape(-1, 6)
    keyed = keyed[np.lexsort(keyed.T[::-1])]
    return hashlib.sha256(np.ascontiguousarray(keyed, "<f8").tobytes()).hexdigest()


def velocity_at(x, y):
    """(u, v) = (d psi/dy, -d psi/dx), zero at y <= 0.25."""
    s = y - 0.25
    f_prime = 4 * s * (1 - y) / 0.75**2
    g = s**2 * (1 - y)**2 / 0.75**4
    g_prime = (2 * s * (1 - y)**2 - 2 * s**2 * (1 - y)) / 0.75**4
    u = U * (f_prime + 0.3 * x * (2 - x) * g_prime)
    v = -U * 0.3 * (2 - 2 * x) * g
    fluid = y > 0.25
    return np.stack([np.where(fluid, u, 0.0), np.where(fluid, v, 0.0)], axis=-1)


def v5_mesh():
    m = rectangle_mesh(2.0, 1.0, 24, 12)
    regions = (m.nodes[m.triangles][:, :, 1].mean(axis=1) >= 0.25).astype(int)
    inlet = np.array([e for e in m.boundary_edges["left"].tolist() if min(m.nodes[e, 1]) >= 0.25 - 1e-12])
    edges = dict(m.boundary_edges, inlet=inlet)
    return Mesh(m.nodes, m.triangles, dict(m.boundary, inlet=np.unique(inlet)), edges, regions, ["solid", "fluid"])


def _rows(points, values):
    keys = np.round(points, 12)
    rows = np.column_stack([keys, values])
    return rows[np.lexsort((rows[:, 1], rows[:, 0]))]


@pytest.fixture(scope="module")
def stored():
    return load_reference(HERE / "conjugate_heat_v5.json")


def test_the_record_and_mesh(stored):
    record = stored.record
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_conjugate_heat.py"]
    assert canonical_sha256(v5_mesh()) == stored.inputs["mesh"]["canonical_sha256"]


@pytest.mark.parametrize("order,stabilization", [(1, "none"), (1, "supg"), (2, "none"), (2, "supg")])
def test_temperatures_equal_scikit_fem_s(stored, order, stabilization):
    mesh = v5_mesh()
    points = cases.dof_coordinates(mesh, 2)
    result = solve_conjugate_heat(
        mesh, thermal_conductivity={"solid": 20.0, "fluid": 0.6},
        volumetric_heat_capacity={"solid": 0.0, "fluid": 4.18e6},
        prescribed_velocity=velocity_at(points[:, 0], points[:, 1]),
        prescribed_temperature={"inlet": 300.0}, heat_source_density={"solid": 2e5, "fluid": 0.0},
        convection={"bottom": (50.0, 290.0)}, element_order=order, stabilization=stabilization)
    ours = _rows(cases.dof_coordinates(mesh, order), result.temperature)
    reference = np.asarray(stored.arrays[f"temperature_p{order}_{stabilization}"])
    assert np.array_equal(ours[:, :2], reference[:, :2])
    span = float(np.ptp(reference[:, 2]))
    difference = float(np.max(np.abs(ours[:, 2] - reference[:, 2]))) / span
    assert difference <= THRESHOLD, difference


# The record of 2026-12-24 (rebaseline: the metric SUPG parameter for P2) keeps the earlier record's arrays for P1 (the
# 1D parameter is unchanged) and for P2 without stabilisation; their SHA-256 over the little-endian float64 bytes:
UNCHANGED = {"temperature_p1_none": "834524d32bfa70d02d90c64032afd87caf09f491e62fac0451331c0bc56e85f0",
             "temperature_p1_supg": "50f2649ace40eeb0d702a376ebaeaffe81ac814acddd88254669f74386d855b3",
             "temperature_p2_none": "09f5bfdf987fb338a61378c8af75804064ce7b9f801b0548ea64a39f48eccaa9"}


@pytest.mark.parametrize("name", sorted(UNCHANGED))
def test_the_rebaseline_kept_p1_and_unstabilised_p2(stored, name):
    array = np.ascontiguousarray(np.asarray(stored.arrays[name], dtype="<f8"))
    assert hashlib.sha256(array.tobytes()).hexdigest() == UNCHANGED[name]
