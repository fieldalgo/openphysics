# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``solve_steady_heat_3d(..., element_order=2)``: the public entry of the ten-node steady solve.

- It returns the private solve's arrays to the bit (``galerkin._thermal3d_p2.solve_steady_heat``, whose
  accuracy and order the other ``test_thermal3d_p2_*`` files hold), on the vertices and on every dof.
- A temperature that is quadratic in z (uniform source, a fixed face, a convecting face) is in the space:
  every dof within 1e-12 of the rise, and the heat flux at each centroid within 1e-12 of k T'(z).
- The options the ten-node solve does not take, and an element_order other than 1 or 2, are refused by
  name; element_order=1 is the default solve.
"""
import numpy as np
import pytest

from galerkin import box_mesh
from galerkin import _thermal3d_p2 as p2
from galerkin.shape import MeshMotion
from galerkin.thermal3d import QuadraticSteadyHeat3DResult, solve_steady_heat_3d

H, K, Q, HC = 0.04, 50.0, 2e8, 2000.0
INPUTS = dict(thermal_conductivity=K, prescribed_temperature={"z0": 300.0}, heat_source_density=Q,
              convection={"z1": (HC, 300.0)})


def _mesh():
    return box_mesh(0.01, 0.01, H, 2, 2, 8)


def _rise(z):
    slope = (Q * H + HC * Q * H ** 2 / (2 * K)) / (K + HC * H)
    return slope * z - Q * z ** 2 / (2 * K), slope - Q * z / K


def test_the_public_entry_returns_the_private_solve_bit_for_bit():
    mesh = _mesh()
    public = solve_steady_heat_3d(mesh, element_order=2, **INPUTS)
    private = p2.solve_steady_heat(mesh, preconditioner="diagonal", **INPUTS)
    assert isinstance(public, QuadraticSteadyHeat3DResult)
    for name in ("temperature", "heat_flux", "generated_heat_rate", "reaction_heat_rate", "residual_heat_rate",
                 "outward_prescribed_heat_rate", "outward_convective_heat_rate", "full_temperature",
                 "full_generated_heat_rate", "full_reaction_heat_rate", "full_residual_heat_rate",
                 "full_outward_prescribed_heat_rate", "full_outward_convective_heat_rate"):
        np.testing.assert_array_equal(getattr(public, name), getattr(private, name), err_msg=name)
    np.testing.assert_array_equal(public.prescribed_dof_ids, private.prescribed_dofs)
    n = mesh.num_nodes
    np.testing.assert_array_equal(public.prescribed_node_ids, private.prescribed_dofs[private.prescribed_dofs < n])
    np.testing.assert_array_equal(public.quadratic_mesh.nodes, private.space.nodes)
    assert public.relative_conservation_residual == private.relative_conservation_residual
    assert public.units["full_temperature"] == "K" and public.units["full_reaction_heat_rate"] == "W"


def test_a_temperature_quadratic_in_z_is_reproduced_at_every_dof():
    result = solve_steady_heat_3d(_mesh(), element_order=2, **INPUTS)
    rise, gradient = _rise(result.quadratic_mesh.nodes[:, 2])
    error = np.abs(result.full_temperature - 300.0 - rise).max() / rise.max()
    linear = result.quadratic_mesh.linear_mesh
    zc = linear.nodes[linear.tets, 2].mean(axis=1)
    flux = result.heat_flux - np.column_stack([np.zeros_like(zc), np.zeros_like(zc), -K * _rise(zc)[1]])
    print("rise", rise.max(), "error", error, "flux", np.abs(flux).max() / (K * np.abs(gradient).max()))
    assert error <= 1e-12
    assert np.abs(flux).max() <= 1e-12 * K * np.abs(gradient).max()
    total = result.generated_heat_rate.sum() + result.reaction_heat_rate.sum() - result.outward_convective_heat_rate.sum()
    assert abs(total) <= 1e-10 * Q * 0.01 * 0.01 * H
    np.testing.assert_allclose(result.reaction_heat_rate.sum(), result.full_reaction_heat_rate.sum(), rtol=1e-13)


@pytest.mark.parametrize("name, value", [
    ("motion", "motion"), ("thermal_contact_conductance", {("a", "b"): 1.0}), ("radiation", {"z1": (0.5, 300.0)}),
    ("natural_convection", {"z1": (2.0, 300.0)}), ("enclosure_radiation", {"z1": (0.5, 300.0)})])
def test_options_the_ten_node_solve_does_not_take_are_refused_by_name(name, value):
    mesh = _mesh()
    if value == "motion":
        value = MeshMotion(design_velocity=np.zeros_like(mesh.nodes), t=0.0)
    with pytest.raises(ValueError, match=f"element_order=2 does not take {name}$"):
        solve_steady_heat_3d(mesh, element_order=2, **INPUTS, **{name: value})


@pytest.mark.parametrize("order", [0, 3, 1.0, 2.0, "2", True, None])
def test_an_element_order_other_than_one_or_two_is_refused(order):
    with pytest.raises(ValueError, match=r"element_order must be 1 \(linear\) or 2 \(quadratic\)"):
        solve_steady_heat_3d(_mesh(), element_order=order, **INPUTS)


def test_element_order_one_is_the_default_solve():
    mesh = _mesh()
    inputs = {**INPUTS, "prescribed_temperature": dict.fromkeys(np.unique(mesh.tagged_faces["z0"]).tolist(), 300.0)}
    a = solve_steady_heat_3d(mesh, **inputs)
    b = solve_steady_heat_3d(mesh, element_order=1, **inputs)
    assert type(a).__name__ == "SteadyHeat3DResult"
    np.testing.assert_array_equal(a.temperature, b.temperature)
    np.testing.assert_array_equal(a.reaction_heat_rate, b.reaction_heat_rate)
