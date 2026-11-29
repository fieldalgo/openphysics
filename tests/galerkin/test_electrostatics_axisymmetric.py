# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Axisymmetric electrostatics: solve_electrostatics and capacitance_matrix with
coordinate_system="axisymmetric" on (r, z) meshes.

References are closed forms written here, independent of the engine: the coaxial
capacitance 2 pi eps L / ln(b/a) and potential, the layered coax with a floating
thin shell, the concentric-sphere capacitance 4 pi eps a b / (b - a) on a mesh that
reaches the axis, and the parallel-plate disk eps pi R^2 / d, which P1 reproduces
exactly. The gates were set from the O(h^2) error model before the thresholds were
read; see docs/packages/galerkin/electrostatics_axisymmetric.md for the measurements.
"""
import dataclasses

import numpy as np
import pytest
from scipy.constants import epsilon_0

import api_scan
from galerkin import (AxisymmetricElectrostaticsResult, ElectrostaticsResult, Mesh, capacitance_matrix,
                      solve_electrostatics)
from galerkin.mesh import layered_rectangle_mesh, rectangle_mesh

AXI = "axisymmetric"


def _coax_mesh(a, b, length, n_r, n_z):
    mesh = rectangle_mesh(1.0, length, n_r, n_z)
    mesh.nodes[:, 0] = a + (b - a)*mesh.nodes[:, 0]
    return mesh


def _sphere_mesh(a, b, n_rho, n_theta):
    """The half annulus a <= rho <= b, 0 <= theta <= pi in (r, z); its theta = 0, pi edges lie on the axis."""
    base = rectangle_mesh(1.0, 1.0, n_rho, n_theta)
    u, v = base.nodes.T
    rho, theta = a + (b - a)*u, np.pi*v
    r = rho*np.sin(theta)
    r[(v == 0) | (v == 1)] = 0.0
    return Mesh(np.column_stack([r, rho*np.cos(theta)]), base.triangles, base.boundary, base.boundary_edges)


def _coax_capacitance(eps_r, a, b, length):
    return 2*np.pi*epsilon_0*eps_r*length/np.log(b/a)


def _orders(errors):
    return [np.log2(e0/e1) for e0, e1 in zip(errors, errors[1:])]


# -- closed forms -------------------------------------------------------------------------------------

def test_coax_capacitance_converges_at_second_order_to_the_closed_form():
    a, b, length, eps_r = 1e-3, 3e-3, 2e-3, 4.0
    exact = _coax_capacitance(eps_r, a, b, length)
    errors = []
    for n in (4, 8, 16, 32):
        mesh = _coax_mesh(a, b, length, n, 2)
        C = capacitance_matrix(mesh, relative_permittivity=eps_r, conductors={"inner": mesh.boundary["left"]},
                               ground=mesh.boundary["right"], coordinate_system=AXI)
        assert C.shape == (1, 1)
        errors.append(abs(C[0, 0]/exact - 1))
    assert min(_orders(errors)) > 1.9, errors
    assert errors[-1] < 2e-4, errors


def test_coax_potential_converges_to_the_logarithm():
    a, b, length, volts = 1e-3, 3e-3, 1e-3, 5.0
    errors = []
    for n in (8, 16, 32):                       # r and z refined together (diagonals couple them)
        mesh = _coax_mesh(a, b, length, n, n)
        result = solve_electrostatics(mesh, relative_permittivity=2.0,
                                      conductors={"inner": (mesh.boundary["left"], volts)},
                                      ground=mesh.boundary["right"], coordinate_system=AXI)
        exact = volts*np.log(b/mesh.nodes[:, 0])/np.log(b/a)
        errors.append(np.max(np.abs(result.electric_potential - exact))/volts)
    assert min(_orders(errors)) > 1.95 and errors[-1] < 1e-4, errors


def test_layered_coax_with_a_floating_shell_gives_the_series_matrix():
    """inner (r=a), a thin interior shell (r=c, a node line) and the ground (r=b), two dielectrics."""
    a, c, b, length = 1.0e-3, 1.8e-3, 3.0e-3, 1.0e-3
    eps1, eps2 = 2.2, 9.6
    exact1, exact2 = _coax_capacitance(eps1, a, c, length), _coax_capacitance(eps2, c, b, length)
    exact = np.array([[exact1, -exact1], [-exact1, exact1 + exact2]])
    errors = []
    for n in (8, 16):
        mesh = layered_rectangle_mesh([c - a, b - a], length, n, 2, region_names=["inner", "outer"])
        mesh.nodes[:, 0] += a
        shell = np.flatnonzero(np.isclose(mesh.nodes[:, 0], c, rtol=0, atol=1e-15))
        C = capacitance_matrix(mesh, relative_permittivity={"inner": eps1, "outer": eps2},
                               conductors={"core": mesh.boundary["left"], "shell": shell},
                               ground=mesh.boundary["right"], coordinate_system=AXI)
        errors.append(np.max(np.abs(C - exact))/np.max(np.abs(exact)))
        assert np.array_equal(C, C.T)
        assert np.all(np.linalg.eigvalsh(C) > 0)
    assert errors[-1] < 1e-3 and _orders(errors)[0] > 1.9, errors


def test_concentric_spheres_through_the_axis():
    a, b, eps_r = 1.0, 2.0, 3.0
    exact = 4*np.pi*epsilon_0*eps_r*a*b/(b - a)
    charge_errors, energy_errors = [], []
    for n in (4, 8, 16):
        mesh = _sphere_mesh(a, b, n, 4*n)
        result = solve_electrostatics(mesh, relative_permittivity=eps_r,
                                      conductors={"inner": (mesh.boundary["left"], 1.0)},
                                      ground=mesh.boundary["right"], coordinate_system=AXI)
        assert type(result) is AxisymmetricElectrostaticsResult
        charge, energy = result.charge["inner"], 2*result.stored_energy
        assert abs(charge - energy) <= 1e-9*charge                    # the charge and energy routes
        assert abs(result.charge["inner"] + result.charge["ground"]) <= 1e-10*charge
        charge_errors.append(abs(charge/exact - 1))
        energy_errors.append(abs(energy/exact - 1))
    assert min(_orders(charge_errors)) > 1.9 and charge_errors[-1] < 1e-3, charge_errors
    assert min(_orders(energy_errors)) > 1.9, energy_errors


def test_parallel_plate_disk_on_the_axis_is_exact():
    """A disk electrode of radius R that covers the axis, d above a grounded disk, insulated rim: P1 is exact."""
    R, d, eps_r = 2e-3, 0.5e-3, 4.4
    mesh = rectangle_mesh(R, d, 6, 5)
    result = solve_electrostatics(mesh, relative_permittivity=eps_r, conductors={"top": (mesh.boundary["top"], 1.0)},
                                  ground=mesh.boundary["bottom"], coordinate_system=AXI)
    exact = epsilon_0*eps_r*np.pi*R**2/d
    assert abs(result.charge["top"]/exact - 1) < 1e-12
    assert np.allclose(result.electric_field, [0.0, -1.0/d], rtol=0, atol=1e-9/d)
    C = capacitance_matrix(mesh, relative_permittivity=eps_r, conductors={"top": mesh.boundary["top"]},
                           ground=mesh.boundary["bottom"], coordinate_system=AXI)
    assert abs(C[0, 0]/exact - 1) < 1e-12


def test_charge_and_energy_routes_agree_for_a_multi_conductor_matrix():
    a, c, b, length = 1.0e-3, 1.8e-3, 3.0e-3, 1.0e-3
    mesh = layered_rectangle_mesh([c - a, b - a], length, 6, 3)
    mesh.nodes[:, 0] += a
    shell = np.flatnonzero(np.isclose(mesh.nodes[:, 0], c, rtol=0, atol=1e-15))
    conductors = {"core": mesh.boundary["left"], "shell": shell}
    C = capacitance_matrix(mesh, relative_permittivity=3.0, conductors=conductors,
                           ground=mesh.boundary["right"], coordinate_system=AXI)
    # Superposition: the energy of V = (1, 1) is (1, 1) C (1, 1)^T / 2.
    both = solve_electrostatics(mesh, relative_permittivity=3.0,
                                conductors={name: (nodes, 1.0) for name, nodes in conductors.items()},
                                ground=mesh.boundary["right"], coordinate_system=AXI)
    assert abs(2*both.stored_energy - C.sum()) <= 1e-10*np.max(np.abs(C))
    assert abs(both.charge["core"] + both.charge["shell"] - C.sum()) <= 1e-10*np.max(np.abs(C))


def test_free_charge_is_integrated_over_the_revolution():
    a, b, length, rho = 1e-3, 3e-3, 2e-3, 1e-4
    mesh = _coax_mesh(a, b, length, 6, 4)
    result = solve_electrostatics(mesh, relative_permittivity=1.0, conductors={"inner": (mesh.boundary["left"], 0.0)},
                                  ground=mesh.boundary["right"], free_charge_density=rho, coordinate_system=AXI)
    volume = np.pi*(b**2 - a**2)*length
    assert abs(result.free_charge/(rho*volume) - 1) < 1e-12
    assert abs(np.sum(result.applied_charge) - result.free_charge) < 1e-12*abs(result.free_charge)
    assert abs(result.charge["inner"] + result.charge["ground"] + result.free_charge) < 1e-10*abs(result.free_charge)
    seen = []
    result = solve_electrostatics(mesh, relative_permittivity=1.0, conductors={"inner": (mesh.boundary["left"], 0.0)},
                                  ground=mesh.boundary["right"], coordinate_system=AXI,
                                  free_charge_density=lambda r, z: seen.append(r) or rho*np.ones_like(r))
    assert np.all(seen[0] > a) and abs(result.free_charge/(rho*volume) - 1) < 1e-12


# -- surface and planar default -----------------------------------------------------------------------

def test_result_surface_names_totals_and_units():
    rules = api_scan.load_rules()
    names = [f.name for f in dataclasses.fields(AxisymmetricElectrostaticsResult)]
    planar = [f.name for f in dataclasses.fields(ElectrostaticsResult)]
    assert names == [n.removesuffix("_per_depth") for n in planar]
    for name, unit in AxisymmetricElectrostaticsResult.UNITS.items():
        assert unit == rules.registry[name][1] and "result" in rules.registry[name][0], name
    assert set(AxisymmetricElectrostaticsResult.UNITS) == set(names) - {"mesh", "conductor_node_ids"}
    mesh = _coax_mesh(1e-3, 3e-3, 1e-3, 2, 1)
    result = solve_electrostatics(mesh, relative_permittivity=2.0, conductors={"inner": (mesh.boundary["left"], 1.0)},
                                  ground=mesh.boundary["right"], coordinate_system=AXI)
    assert result.coordinate_system == AXI and result.units["charge"] == "C"
    with pytest.raises(AttributeError, match=r"full revolution, so its charges and energies are totals in C"):
        result.charge_per_depth
    with pytest.raises(AttributeError, match=r"totals in J \('stored_energy'\)"):
        result.stored_energy_per_depth
    with pytest.raises(dataclasses.FrozenInstanceError):
        result.charge = {}


def test_cartesian_default_is_unchanged():
    mesh = _coax_mesh(1.0, 3.0, 1.0, 4, 2)
    kwargs = dict(relative_permittivity=2.2, conductors={"inner": (mesh.boundary["left"], 1.0)},
                  ground=mesh.boundary["right"], free_charge_density=1e-6)
    default = solve_electrostatics(mesh, **kwargs)
    explicit = solve_electrostatics(mesh, **kwargs, coordinate_system="cartesian")
    assert type(default) is type(explicit) is ElectrostaticsResult and default.coordinate_system == "cartesian"
    assert np.array_equal(default.electric_potential, explicit.electric_potential)
    assert default.charge_per_depth == explicit.charge_per_depth
    axi = solve_electrostatics(mesh, **kwargs, coordinate_system=AXI)
    assert not np.array_equal(axi.electric_potential, default.electric_potential)


# -- refusals -----------------------------------------------------------------------------------------

def test_refusals():
    mesh = _coax_mesh(1e-3, 3e-3, 1e-3, 3, 2)
    left, right = mesh.boundary["left"], mesh.boundary["right"]
    with pytest.raises(ValueError, match="coordinate_system must be"):
        solve_electrostatics(mesh, relative_permittivity=1.0, conductors={"inner": (left, 1.0)}, ground=right,
                             coordinate_system="cylindrical")
    with pytest.raises(ValueError, match="coordinate_system must be"):
        capacitance_matrix(mesh, relative_permittivity=1.0, conductors={"inner": left}, ground=right,
                           coordinate_system="polar")
    shifted = _coax_mesh(-1e-3, 3e-3, 1e-3, 3, 2)
    with pytest.raises(ValueError, match="radius r must be nonnegative"):
        solve_electrostatics(shifted, relative_permittivity=1.0, conductors={"inner": (left, 1.0)}, ground=right,
                             coordinate_system=AXI)
    with pytest.raises(TypeError, match="SI numbers only"):
        solve_electrostatics(mesh, relative_permittivity="4", conductors={"inner": (left, 1.0)}, ground=right,
                             coordinate_system=AXI)
    disk = rectangle_mesh(1e-3, 1e-3, 3, 3)
    with pytest.raises(ValueError, match="conductor 'wire' lies only on the symmetry axis"):
        solve_electrostatics(disk, relative_permittivity=1.0, conductors={"wire": (disk.boundary["left"], 1.0)},
                             ground=disk.boundary["right"], coordinate_system=AXI)
    with pytest.raises(ValueError, match="ground lies only on the symmetry axis"):
        capacitance_matrix(disk, relative_permittivity=1.0, conductors={"rim": disk.boundary["right"]},
                           ground=disk.boundary["left"], coordinate_system=AXI)
    # the same axis line is an ordinary Dirichlet line in the plane
    solve_electrostatics(disk, relative_permittivity=1.0, conductors={"wire": (disk.boundary["left"], 1.0)},
                         ground=disk.boundary["right"])


def test_jax_permittivity_carries_the_derivative():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    jnp = jax.numpy
    mesh = _coax_mesh(1e-3, 3e-3, 1e-3, 4, 2)

    def c(eps):
        return capacitance_matrix(mesh, relative_permittivity=eps, conductors={"inner": mesh.boundary["left"]},
                                  ground=mesh.boundary["right"], coordinate_system=AXI)[0, 0]

    value, slope = jax.value_and_grad(c)(jnp.asarray(3.0))
    assert abs(float(slope)*3.0/float(value) - 1) < 1e-12
