# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.conjugate_heat: no flow equals galerkin.thermal (V4, registered 2026-12-15 before any run), the
heat-rate identities, region_submesh and the input checks.

V4: two regions (k 1 and 50), source 1e3 W/m^3, 300 K on the left, 200 W/m^2 in on the top, convection
20 W/(m^2 K) to 280 K on the bottom, rectangle_mesh(2, 1, 24, 12): with u = 0, and with rho_c = 0 under a
nonzero velocity, P1, both stabilizations, the temperature and every shared nodal rate equal
solve_steady_heat's to 1e-12 of their scale. Measured: <= 4.7e-14.
"""
import numpy as np
import pytest

import conjugate_heat_cases as cases
from galerkin.conjugate_heat import AdvectedRegionsWarning, region_submesh, solve_conjugate_heat
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.stokes import solve_stokes
from galerkin.thermal import solve_steady_heat

SHARED = ("generated_heat_rate_per_depth", "reaction_heat_rate_per_depth", "outward_prescribed_heat_rate_per_depth",
          "ambient_convective_heat_rate_per_depth", "outward_convective_heat_rate_per_depth")


def two_regions():
    m = rectangle_mesh(2.0, 1.0, 24, 12)
    regions = (m.nodes[m.triangles][:, :, 0].mean(axis=1) > 1).astype(int)
    return Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, regions, ["a", "b"])


@pytest.mark.parametrize("stabilization", ["supg", "none"])
@pytest.mark.parametrize("velocity,heat_capacity", [((0.0, 0.0), 1e6), ((3.0, 1.0), 0.0)])
def test_v4_without_advection_equals_the_steady_heat_solver(velocity, heat_capacity, stabilization):
    mesh = two_regions()
    k = {"a": 1.0, "b": 50.0}
    prescribed = {int(n): 300.0 for n in mesh.boundary["left"]}
    common = dict(heat_source_density=1e3, inward_heat_flux={"top": 200.0}, convection={"bottom": (20.0, 280.0)})
    reference = solve_steady_heat(mesh, thermal_conductivity=k, prescribed_temperature=prescribed, **common)
    result = solve_conjugate_heat(mesh, thermal_conductivity=k, volumetric_heat_capacity=heat_capacity,
                                  prescribed_velocity=velocity, prescribed_temperature=prescribed,
                                  stabilization=stabilization,
                                  **common)
    span = np.ptp(reference.temperature)
    assert np.max(np.abs(result.temperature - reference.temperature)) <= 1e-12 * span
    for name in SHARED:
        ours, theirs = getattr(result, name), getattr(reference, name)
        assert np.max(np.abs(ours - theirs)) <= 1e-12 * np.sum(np.abs(theirs)), name
    assert np.all(result.advective_heat_rate_per_depth == 0.0) or heat_capacity == 0.0


@pytest.mark.parametrize("order", [1, 2])
def test_heat_rate_identities_with_flow_source_flux_and_convection(order):
    mesh = two_regions()
    # the flow crosses both regions by design (rho_c jumps under u . n): the engine says it moves both
    with pytest.warns(AdvectedRegionsWarning, match="'a', 'b'"):
        result = solve_conjugate_heat(
            mesh, thermal_conductivity={"a": 1.0, "b": 50.0}, volumetric_heat_capacity={"a": 1e3, "b": 2e3},
            prescribed_velocity=lambda x, y: np.stack([0.01 + 0 * x, 0.002 * np.sin(np.pi * y)], axis=-1),
            prescribed_temperature={"left": 300.0}, heat_source_density=lambda p: 1e3 * p[:, 1],
            inward_heat_flux={"top": 200.0}, convection={"bottom": (20.0, 280.0)}, element_order=order)
    (first, first_scale), (second, second_scale) = cases.balance_terms(result)
    assert abs(first) <= 1e-10 * first_scale and abs(second) <= 1e-10 * second_scale
    # rho_c jumps at x = 1 under u . n = 0.01: the interior edges carry the jump term
    assert result.interior_jump_heat_rate_per_depth != 0.0
    assert set(result.outward_enthalpy_flow_per_depth) == set(mesh.boundary_edges)
    assert sum(result.outward_enthalpy_flow_per_depth.values()) == pytest.approx(
        result.exterior_enthalpy_outflow_per_depth, rel=1e-12)
    assert result.units["temperature"] == "K" and result.units["peclet_number"] == "1"


def channel_with_wall():
    m = rectangle_mesh(2.0, 1.0, 16, 8)
    regions = (m.nodes[m.triangles][:, :, 1].mean(axis=1) > 0.25).astype(int)
    return Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, regions, ["solid", "fluid"])


def test_region_submesh_tags_the_interface_and_keeps_exterior_tags():
    mesh = channel_with_wall()
    fluid = region_submesh(mesh, ["fluid"])
    assert fluid.region_names == ["fluid"] and len(fluid.triangles) == int(np.sum(mesh.regions == 1))
    assert set(fluid.boundary_edges) == {"left", "right", "top", "interface"}
    assert np.allclose(fluid.nodes[fluid.boundary_edges["interface"]][..., 1], 0.25)
    assert len(fluid.boundary_edges["interface"]) == 16


def test_a_flow_that_slips_on_the_interface_is_refused():
    mesh = channel_with_wall()
    fluid = region_submesh(mesh, ["fluid"])
    inflow = lambda x, y: np.stack([(y - 0.25) * (1 - y), 0 * y], axis=-1)  # noqa: E731
    slipping = solve_stokes(fluid, dynamic_viscosity=1.0, prescribed_velocity={"left": inflow})
    with pytest.raises(ValueError, match="no-slip"):
        solve_conjugate_heat(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                             prescribed_velocity=slipping,
                             prescribed_temperature={"left": 300.0})
    held = solve_stokes(fluid, dynamic_viscosity=1.0,
                        prescribed_velocity={"left": inflow, "interface": (0.0, 0.0)})
    result = solve_conjugate_heat(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                                  prescribed_velocity=held,
                                  prescribed_temperature={"left": 300.0})
    assert np.all(result.peclet_number[mesh.regions == 0] == 0.0)


def test_input_checks():
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    base = dict(thermal_conductivity=1.0, volumetric_heat_capacity=1.0, prescribed_velocity=(1.0, 0.0))
    with pytest.raises(ValueError, match="element_order"):
        solve_conjugate_heat(mesh, prescribed_temperature={"left": 1.0}, element_order=3, **base)
    with pytest.raises(ValueError, match="stabilization"):
        solve_conjugate_heat(mesh, prescribed_temperature={"left": 1.0}, stabilization="upwind", **base)
    with pytest.raises(ValueError, match="each connected component"):
        solve_conjugate_heat(mesh, prescribed_temperature={}, **base)
    with pytest.raises(ValueError, match="midpoint"):
        solve_conjugate_heat(mesh, prescribed_temperature={int(n): 1.0 for n in mesh.boundary["left"]},
                             element_order=2, **base)
    with pytest.raises(ValueError, match="two temperatures"):
        solve_conjugate_heat(mesh, prescribed_temperature={"left": 1.0, "bottom": 2.0}, **base)
    with pytest.raises(ValueError, match="prescribed_velocity must be"):
        solve_conjugate_heat(mesh, prescribed_temperature={"left": 1.0}, thermal_conductivity=1.0,
                             volumetric_heat_capacity=1.0, prescribed_velocity=np.zeros((3, 2)))
    with pytest.raises(ValueError, match=">= 0"):
        solve_conjugate_heat(mesh, prescribed_temperature={"left": 1.0}, thermal_conductivity=1.0,
                             volumetric_heat_capacity=-1.0, prescribed_velocity=(0.0, 0.0))
    with pytest.raises(TypeError, match="SI numbers only"):
        solve_conjugate_heat(mesh, prescribed_temperature={"left": "300 K"}, **base)


def test_a_flow_solved_on_the_fluid_regions_does_not_warn():
    """Two fluid regions (the channel cut at x = 1) above a wall with rho_c = 0, as simcase gives a steady solid,
    under one Stokes flow solved on the fluid's sub-mesh: the flow is zero outside the regions it was solved on, so
    it carries no solid and the engine does not warn (it did, for any two moved regions). A
    constant velocity over the same regions still warns."""
    import warnings

    m = channel_with_wall()
    centre = m.nodes[m.triangles].mean(axis=1)
    regions = np.where(centre[:, 1] > 0.25, np.where(centre[:, 0] < 1.0, 1, 2), 0)
    mesh = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, regions, ["solid", "fluid_a", "fluid_b"])
    fluid = region_submesh(mesh, ["fluid_a", "fluid_b"])
    inflow = lambda x, y: np.stack([(y - 0.25) * (1 - y), 0 * y], axis=-1)  # noqa: E731
    flow = solve_stokes(fluid, dynamic_viscosity=1.0, prescribed_velocity={"left": inflow, "interface": (0.0, 0.0)})
    heat = dict(thermal_conductivity=1.0, volumetric_heat_capacity={"solid": 0.0, "fluid_a": 1.0, "fluid_b": 1.0},
                prescribed_temperature={"left": 300.0}, heat_source_density=1.0)
    with warnings.catch_warnings():
        warnings.simplefilter("error", AdvectedRegionsWarning)
        solve_conjugate_heat(mesh, prescribed_velocity=flow, **heat)
    with pytest.warns(AdvectedRegionsWarning, match="'fluid_a', 'fluid_b'"):
        solve_conjugate_heat(mesh, prescribed_velocity=(0.1, 0.0), **heat)
