# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""SK: galerkin.poroelasticity and galerkin.porous_flow against stored scikit-fem 12.0.2 values (registered gate SK).

The record (reference_values/scikit-fem/poroelasticity2d.json) is an independent scikit-fem solve of the same
discretization: the unit square on the 6 x 6 structured rule, region "b" above y = 1/2 with the rotated anisotropic
permeability, gravity in the Darcy flux; Taylor-Hood Biot with backward Euler (3 steps) and BDF2 (4 steps: one
backward-Euler start, then 3 BDF2 steps), and a P2 transient Darcy run with BDF2 (4 steps). Registered threshold:
max |difference| / span <= 1e-9 for u, p (Biot) and p (Darcy), at every step, the values matched by dof
coordinates. The product's own fluid and force balances on these runs are gate B6. Code-to-code evidence by the same
author on both sides, not analytical or convergence evidence.
"""
from pathlib import Path

import numpy as np
import pytest

from reference_loader import load_reference
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.poroelasticity import solve_poroelasticity
from galerkin.porous_flow import solve_transient_darcy

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
THRESHOLD = 1e-9


@pytest.fixture(scope="module")
def ref():
    record = load_reference(HERE / "poroelasticity2d.json")
    assert record.record["comparison"] == "same-discretization"
    return record


def two_regions():
    m = rectangle_mesh(1.0, 1.0, 6, 6)
    upper = m.nodes[m.triangles].mean(axis=1)[:, 1] > 0.5
    return Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, upper.astype(int), ["a", "b"])


def permeability(inputs):
    return {"a": np.array(inputs["material"]["permeability_a"]), "b": np.array(inputs["material"]["permeability_b"])}


def order(points, where):
    """Index into ``points`` of each row of ``where`` (exact up to 1e-12)."""
    d = np.abs(points[None, :, :] - where[:, None, :]).max(axis=2)
    idx = np.argmin(d, axis=1)
    assert np.all(d[np.arange(len(where)), idx] <= 1e-12) and len(set(idx)) == len(where)
    return idx


def span(a):
    return float(np.max(a) - np.min(a))


@pytest.mark.parametrize("key,scheme,steps", [("be", "backward_euler", 3), ("bdf2", "bdf2", 4)])
def test_sk_biot_matches_stored_scikit_fem_values(ref, key, scheme, steps, record_property):
    inputs, arrays = ref.inputs, ref.arrays
    mat, loads = inputs["material"], inputs["loads"]
    mesh = two_regions()
    dt = inputs["time"]["dt"]
    r = solve_poroelasticity(
        mesh, youngs_modulus=mat["youngs_modulus"], poisson_ratio=mat["poisson_ratio"],
        biot_coefficient=mat["biot_coefficient"], storage_coefficient=mat["storage_coefficient"],
        permeability=permeability(inputs), dynamic_viscosity=mat["dynamic_viscosity"],
        time=dt * np.arange(steps + 1), time_integration=scheme,
        prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0, ("left", 0): 0.0},
        prescribed_pore_pressure={"top": 0.0}, traction={"top": tuple(loads["traction_top"])},
        inward_volumetric_flux={"right": loads["inward_volumetric_flux_right"]},
        body_force_density=tuple(loads["body_force_density"]), fluid_source_density=loads["fluid_source_density"],
        fluid_mass_density=loads["fluid_mass_density"],
        gravitational_acceleration=tuple(loads["gravitational_acceleration"]))
    dofs = np.concatenate([mesh.nodes, mesh.nodes[r.edges].mean(axis=1)])
    iu = order(dofs, np.asarray(arrays[f"biot_{key}_displacement_points"]))
    ip = order(mesh.nodes, np.asarray(arrays[f"biot_{key}_pressure_points"]))
    u_ref, p_ref = np.asarray(arrays[f"biot_{key}_displacement"]), np.asarray(arrays[f"biot_{key}_pore_pressure"])
    u, p = r.displacement[:, iu], r.pore_pressure[:, ip]
    du = float(np.max(np.abs(u - u_ref)) / span(u_ref))
    dp = float(np.max(np.abs(p - p_ref)) / span(p_ref))
    record_property("sk_biot_" + key, {"u": du, "p": dp})
    assert du <= THRESHOLD and dp <= THRESHOLD, (du, dp)
    assert np.max(np.abs(r.fluid_balance_residual)) <= 1e-10 and np.max(np.abs(r.force_balance_residual)) <= 1e-10


def test_sk_darcy_p2_matches_stored_scikit_fem_values(ref, record_property):
    inputs, arrays = ref.inputs, ref.arrays
    mat, loads = inputs["material"], inputs["loads"]
    mesh = two_regions()
    dt, steps = inputs["time"]["dt"], inputs["time"]["darcy_bdf2_steps"]
    d = solve_transient_darcy(
        mesh, permeability=permeability(inputs), dynamic_viscosity=mat["dynamic_viscosity"],
        storage_coefficient=mat["darcy_storage_coefficient"], time=dt * np.arange(steps + 1), element_order=2,
        initial_pore_pressure=0.0, time_integration="bdf2",
        prescribed_pore_pressure={"left": lambda pts, t: 1e4 * (1.0 - pts[:, 1]), "top": 0.0},
        inward_volumetric_flux={"right": loads["inward_volumetric_flux_right"]},
        fluid_mass_density=loads["fluid_mass_density"],
        gravitational_acceleration=tuple(loads["gravitational_acceleration"]))
    dofs = np.concatenate([mesh.nodes, mesh.nodes[d.edges].mean(axis=1)])
    ip = order(dofs, np.asarray(arrays["darcy_p2_points"]))
    p_ref = np.asarray(arrays["darcy_p2_pore_pressure"])
    dp = float(np.max(np.abs(d.pore_pressure[:, ip] - p_ref)) / span(p_ref))
    record_property("sk_darcy_p2", dp)
    assert dp <= THRESHOLD, dp
    assert np.max(np.abs(d.fluid_balance_residual)) <= 1e-10
