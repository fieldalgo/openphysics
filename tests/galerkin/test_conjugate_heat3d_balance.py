# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.conjugate_heat3d: no flow equals the 3D heat solvers (V4, registered 2026-12-15 before any run), the
heat-rate identities, region_submesh_3d and the input checks.

V4: box_mesh(2, 1, 1, 8, 4, 4), two regions (k 1 and 50), source 1e3 W/m^3, 300 K on x0, 200 W/m^2 in on z1,
convection 20 W/(m^2 K) to 280 K on z0; u = 0, and rho_c = 0 under a nonzero velocity; P1 against
solve_steady_heat_3d and P2 against the quadratic steady solver; both stabilizations: temperature and the shared
rates to 1e-12 of their scale. Measured <= 2.2e-14.
"""
import numpy as np
import pytest

import conjugate_heat3d_cases as cases
from galerkin import _thermal3d_p2 as thermal_p2
from galerkin.conjugate_heat3d import region_submesh_3d, solve_conjugate_heat_3d
from galerkin.mesh3d import box_mesh
from galerkin.stokes3d import solve_stokes_3d
from galerkin.thermal3d import solve_steady_heat_3d

SHARED = ("generated_heat_rate", "reaction_heat_rate", "outward_prescribed_heat_rate", "outward_convective_heat_rate")


def two_regions():
    return cases.with_regions(box_mesh(2.0, 1.0, 1.0, 8, 4, 4), lambda c: c[:, 0] < 1, names=("a", "b"))


@pytest.fixture(scope="module")
def references():
    mesh = two_regions()
    k = {"a": 1.0, "b": 50.0}
    common = dict(heat_source_density=1e3, inward_heat_flux={"z1": 200.0}, convection={"z0": (20.0, 280.0)})
    linear = solve_steady_heat_3d(mesh, thermal_conductivity=k, prescribed_temperature={
        int(n): 300.0 for n in np.unique(mesh.tagged_faces["x0"])}, **common)
    quadratic = thermal_p2.solve_steady_heat(mesh, thermal_conductivity=k, prescribed_temperature={"x0": 300.0},
                                             **common)
    return mesh, k, common, {1: (linear.temperature, {n: getattr(linear, n) for n in SHARED}),
                             2: (quadratic.full_temperature, {n: getattr(quadratic, "full_" + n) for n in SHARED})}


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("stabilization", ["supg", "none"])
@pytest.mark.parametrize("velocity,heat_capacity", [((0.0, 0.0, 0.0), 1e6), ((3.0, 1.0, 0.5), 0.0)])
def test_v4_without_advection_equals_the_heat_solver(references, velocity, heat_capacity, stabilization, order):
    mesh, k, common, refs = references
    temperature, rates = refs[order]
    result = solve_conjugate_heat_3d(mesh, thermal_conductivity=k, volumetric_heat_capacity=heat_capacity,
                                     prescribed_velocity=velocity, prescribed_temperature={"x0": 300.0},
                                     element_order=order, stabilization=stabilization, **common)
    assert np.max(np.abs(result.temperature - temperature)) <= 1e-12 * np.ptp(temperature)
    for name in SHARED:
        assert np.max(np.abs(getattr(result, name) - rates[name])) <= 1e-12 * np.sum(np.abs(rates[name])), name


@pytest.mark.parametrize("order", [1, 2])
def test_heat_rate_identities_with_flow_source_flux_and_convection(order):
    mesh = two_regions()
    result = solve_conjugate_heat_3d(
        mesh, thermal_conductivity={"a": 1.0, "b": 50.0}, volumetric_heat_capacity={"a": 1e3, "b": 2e3},
        prescribed_velocity=lambda p: np.column_stack([0.01 + 0 * p[:, 0], 0.002 * np.sin(np.pi * p[:, 1]),
                                                      0 * p[:, 2]]),
        prescribed_temperature={"x0": 300.0}, heat_source_density=lambda p: 1e3 * p[:, 2],
        inward_heat_flux={"z1": 200.0}, convection={"z0": (20.0, 280.0)}, element_order=order)
    assert cases.balance_ok(result)
    assert result.interior_jump_heat_rate != 0.0                    # rho_c jumps at x = 1 under u . n = 0.01
    assert set(result.outward_enthalpy_flow) == set(mesh.tagged_faces)
    assert sum(result.outward_enthalpy_flow.values()) == pytest.approx(result.exterior_enthalpy_outflow, rel=1e-12)
    assert result.units["temperature"] == "K" and result.units["advective_heat_rate"] == "W"


def channel_with_wall():
    return cases.with_regions(box_mesh(2.0, 1.0, 1.0, 8, 4, 4), lambda c: c[:, 2] < 0.25)


def test_region_submesh_3d_tags_the_interface():
    mesh = channel_with_wall()
    fluid = region_submesh_3d(mesh, ["fluid"])
    assert fluid.region_names == ["fluid"] and fluid.num_tets == int(np.sum(mesh.regions == 1))
    assert "interface" in fluid.tagged_faces and "z0" not in fluid.tagged_faces
    assert np.allclose(fluid.nodes[fluid.tagged_faces["interface"]][..., 2], 0.25)
    assert len(fluid.tagged_faces["interface"]) == 2 * 8 * 4


def test_a_flow_that_slips_on_the_interface_is_refused():
    mesh = channel_with_wall()
    fluid = region_submesh_3d(mesh, ["fluid"])
    inflow = lambda p: np.column_stack([(p[:, 2] - 0.25) * (1 - p[:, 2]), 0 * p[:, 0], 0 * p[:, 0]])  # noqa: E731
    slipping = solve_stokes_3d(fluid, dynamic_viscosity=1.0, prescribed_velocity={"x0": inflow})
    with pytest.raises(ValueError, match="no-slip"):
        solve_conjugate_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                                prescribed_velocity=slipping, prescribed_temperature={"x0": 300.0})
    held = solve_stokes_3d(fluid, dynamic_viscosity=1.0,
                           prescribed_velocity={"x0": inflow, "interface": (0.0, 0.0, 0.0)})
    result = solve_conjugate_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                                     prescribed_velocity=held, prescribed_temperature={"x0": 300.0})
    assert np.all(result.peclet_number[mesh.regions == 0] == 0.0)


def test_input_checks():
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    base = dict(thermal_conductivity=1.0, volumetric_heat_capacity=1.0, prescribed_velocity=(1.0, 0.0, 0.0))
    with pytest.raises(ValueError, match="element_order"):
        solve_conjugate_heat_3d(mesh, prescribed_temperature={"x0": 1.0}, element_order=3, **base)
    with pytest.raises(ValueError, match="stabilization"):
        solve_conjugate_heat_3d(mesh, prescribed_temperature={"x0": 1.0}, stabilization="upwind", **base)
    with pytest.raises(ValueError, match="each connected component"):
        solve_conjugate_heat_3d(mesh, prescribed_temperature={}, **base)
    with pytest.raises(ValueError, match="midpoint"):
        solve_conjugate_heat_3d(mesh, prescribed_temperature={int(n): 1.0 for n in np.unique(mesh.tagged_faces["x0"])},
                                element_order=2, **base)
    with pytest.raises(ValueError, match="two temperatures"):
        solve_conjugate_heat_3d(mesh, prescribed_temperature={"x0": 1.0, "y0": 2.0}, **base)
    with pytest.raises(ValueError, match="prescribed_velocity must be"):
        solve_conjugate_heat_3d(mesh, prescribed_temperature={"x0": 1.0}, thermal_conductivity=1.0,
                                volumetric_heat_capacity=1.0, prescribed_velocity=np.zeros((3, 3)))
    with pytest.raises(ValueError, match=">= 0"):
        solve_conjugate_heat_3d(mesh, prescribed_temperature={"x0": 1.0}, thermal_conductivity=1.0,
                                volumetric_heat_capacity=-1.0, prescribed_velocity=(0.0, 0.0, 0.0))
    with pytest.raises(TypeError, match="SI numbers only"):
        solve_conjugate_heat_3d(mesh, prescribed_temperature={"x0": "300 K"}, **base)
