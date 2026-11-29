# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) electrostatics: element_order=2 for solve_electrostatics and capacitance_matrix,
planar and axisymmetric, with and without the open boundary.

References are closed forms written here: the axisymmetric coax (straight boundaries in (r, z),
so no geometric error), the planar coax on an annulus mesh, the planar uniform charge between
grounded plates (a quadratic potential, exact for P2), and the isolated sphere in open space.
The observed orders are reported in docs/packages/galerkin/electrostatics_p2.md; gates marked
there as "after" were set after a first measurement run.
"""
import numpy as np
import pytest
from scipy.constants import epsilon_0

from galerkin import annulus_mesh, capacitance_matrix, rectangle_mesh, solve_electrostatics
from galerkin.mesh import layered_rectangle_mesh

import test_electrostatics_open_boundary as open_space

AXI = "axisymmetric"


def _coax_mesh(a, b, length, n):
    mesh = rectangle_mesh(1.0, length, n, n)
    mesh.nodes[:, 0] = a + (b - a)*mesh.nodes[:, 0]
    return mesh


def _orders(errors):
    return [np.log2(e0/e1) for e0, e1 in zip(errors, errors[1:])]


def _coax_errors(order, sizes):
    a, b, length, eps_r = 1e-3, 3e-3, 2e-3, 4.0
    exact = 2*np.pi*epsilon_0*eps_r*length/np.log(b/a)
    capacitance, potential = [], []
    for n in sizes:
        mesh = _coax_mesh(a, b, length, n)
        C = capacitance_matrix(mesh, relative_permittivity=eps_r, conductors={"inner": mesh.boundary["left"]},
                               ground=mesh.boundary["right"], coordinate_system=AXI, element_order=order)
        result = solve_electrostatics(mesh, relative_permittivity=eps_r, conductors={"inner": (mesh.boundary["left"], 1.0)},
                                      ground=mesh.boundary["right"], coordinate_system=AXI, element_order=order)
        assert abs(result.charge["inner"] - 2*result.stored_energy) <= 1e-12*result.charge["inner"]
        assert abs(result.charge["inner"] - C[0, 0]) <= 1e-12*C[0, 0]
        capacitance.append(abs(C[0, 0]/exact - 1))
        potential.append(np.max(np.abs(result.electric_potential - np.log(b/mesh.nodes[:, 0])/np.log(b/a))))
    return capacitance, potential


def test_axisymmetric_coax_converges_at_fourth_order_in_capacitance():
    capacitance, potential = _coax_errors(2, (2, 4, 8, 16))
    assert min(_orders(capacitance)) > 3.4 and capacitance[-1] < 5e-7, capacitance
    assert min(_orders(potential)) > 2.0 and _orders(potential)[-1] > 2.5 and potential[-1] < 2e-5, potential


def test_p2_beats_p1_at_the_same_number_of_unknowns():
    """P1 on n x n cells and P2 on n/2 x n/2 cells have the same (n + 1)^2 unknowns."""
    p1, _ = _coax_errors(1, (16,))
    p2, _ = _coax_errors(2, (8,))
    assert p2[0] < p1[0]/50, (p1, p2)


def test_planar_uniform_charge_between_grounded_plates_is_exact():
    """-eps V'' = rho with V(0) = V(1) = 0: V = rho x (1 - x) / (2 eps) is quadratic, so P2 is exact."""
    rho, height = 1e-6, 0.5
    mesh = rectangle_mesh(1.0, height, 4, 2)
    kwargs = dict(relative_permittivity=1.0, conductors={"left": (mesh.boundary["left"], 0.0)},
                  ground=mesh.boundary["right"], free_charge_density=rho)
    x = mesh.nodes[:, 0]
    exact_energy = rho**2*height/(24*epsilon_0)
    result = solve_electrostatics(mesh, element_order=2, **kwargs)
    assert np.max(np.abs(result.electric_potential - rho*x*(1 - x)/(2*epsilon_0))) < 1e-12*rho/epsilon_0
    assert abs(result.stored_energy_per_depth/exact_energy - 1) < 1e-12
    assert abs(result.free_charge_per_depth - rho*height) < 1e-12*rho*height
    assert abs(sum(result.charge_per_depth.values()) + result.free_charge_per_depth) < 1e-10*rho*height
    linear = solve_electrostatics(mesh, element_order=1, **kwargs)
    assert abs(linear.stored_energy_per_depth/exact_energy - 1) > 1e-2


def test_planar_annulus_coax():
    errors = {}
    for order in (1, 2):
        errors[order] = []
        for n in (4, 8, 16):
            mesh = annulus_mesh(1.0, 3.0, n, 8*n)
            C = capacitance_matrix(mesh, relative_permittivity=1.0, conductors={"inner": mesh.boundary["inner"]},
                                   ground=mesh.boundary["outer"], element_order=order)
            errors[order].append(abs(C[0, 0]/(2*np.pi*epsilon_0/np.log(3.0)) - 1))
    assert min(_orders(errors[2])) > 2.9 and errors[2][-1] < errors[1][-1]/50, errors


def test_isolated_sphere_in_open_space_is_limited_by_the_polygonal_surface():
    """Straight-sided P2 on a polygonal sphere: second order, the geometry's (see the docs)."""
    exact = 4*np.pi*epsilon_0*2.0
    errors = []
    for n in (4, 8, 16):
        result = open_space._sphere_charge(open_space._shell_mesh(1.0, 2.0, n), 2.0, element_order=2)
        assert abs(result.charge["sphere"] + result.charge["infinity"]) < 1e-10*exact
        assert abs(2*result.stored_energy - result.charge["sphere"]) < 1e-12*exact
        errors.append(abs(result.charge["sphere"]/exact - 1))
    assert min(_orders(errors)) > 1.9 and errors[-1] < 5e-4, errors


def test_layered_coax_matrix_with_a_floating_shell():
    a, c, b, length = 1.0e-3, 1.8e-3, 3.0e-3, 1.0e-3
    exact1 = 2*np.pi*epsilon_0*2.2*length/np.log(c/a)
    exact2 = 2*np.pi*epsilon_0*9.6*length/np.log(b/c)
    exact = np.array([[exact1, -exact1], [-exact1, exact1 + exact2]])
    errors = []
    for n in (2, 4):
        mesh = layered_rectangle_mesh([c - a, b - a], length, n, 2, region_names=["inner", "outer"])
        mesh.nodes[:, 0] += a
        shell = np.flatnonzero(np.isclose(mesh.nodes[:, 0], c, rtol=0, atol=1e-15))
        C = capacitance_matrix(mesh, relative_permittivity={"inner": 2.2, "outer": 9.6},
                               conductors={"core": mesh.boundary["left"], "shell": shell},
                               ground=mesh.boundary["right"], coordinate_system=AXI, element_order=2)
        assert np.array_equal(C, C.T) and np.all(np.linalg.eigvalsh(C) > 0)
        errors.append(np.max(np.abs(C - exact))/np.max(exact))
    assert errors[-1] < 1e-4 and _orders(errors)[0] > 3.4, errors


def test_plain_node_mapping_holds_edges_at_the_mean():
    """Boundary data V = x + 2 y given node by node: P2 reproduces the linear field exactly."""
    mesh = rectangle_mesh(1.0, 1.0, 3, 3)
    boundary = np.unique(np.concatenate([mesh.boundary[k] for k in ("left", "right", "bottom", "top")]))
    data = {int(i): float(mesh.nodes[i, 0] + 2*mesh.nodes[i, 1]) for i in boundary}
    result = solve_electrostatics(mesh, relative_permittivity=1.0, conductors=data, element_order=2)
    assert np.allclose(result.electric_potential, mesh.nodes[:, 0] + 2*mesh.nodes[:, 1], rtol=0, atol=1e-13)
    assert np.allclose(result.electric_field, [-1.0, -2.0], rtol=0, atol=1e-12)
    assert abs(sum(result.charge_per_depth.values())) < 1e-10*max(abs(q) for q in result.charge_per_depth.values())


def test_result_shapes_and_a_lossy_permittivity():
    mesh = _coax_mesh(1e-3, 3e-3, 1e-3, 3)
    result = solve_electrostatics(mesh, relative_permittivity=4.0 + 0.08j, element_order=2, coordinate_system=AXI,
                                  conductors={"inner": (mesh.boundary["left"], 1.0)}, ground=mesh.boundary["right"])
    n, m = len(mesh.nodes), len(mesh.triangles)
    assert result.electric_potential.shape == result.applied_charge.shape == result.reaction_charge.shape == (n,)
    assert result.electric_field.shape == result.electric_flux_density.shape == (m, 2)
    assert set(result.conductor_node_ids) == {"inner", "ground"}
    assert np.array_equal(result.conductor_node_ids["inner"], np.sort(mesh.boundary["left"]))
    C = capacitance_matrix(mesh, relative_permittivity=4.0 + 0.08j, conductors={"inner": mesh.boundary["left"]},
                           ground=mesh.boundary["right"], coordinate_system=AXI, element_order=2)
    assert C[0, 0].imag > 0 and abs(C[0, 0].imag/C[0, 0].real - 0.02) < 1e-12


def test_jax_permittivity_carries_the_derivative():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    mesh = _coax_mesh(1e-3, 3e-3, 1e-3, 3)

    def c(eps):
        return capacitance_matrix(mesh, relative_permittivity=eps, conductors={"inner": mesh.boundary["left"]},
                                  ground=mesh.boundary["right"], coordinate_system=AXI, element_order=2)[0, 0]

    value, slope = jax.value_and_grad(c)(jax.numpy.asarray(3.0))
    assert abs(float(slope)*3.0/float(value) - 1) < 1e-12
    shell = open_space._shell_mesh(1.0, 2.0, 3)

    def c_open(eps):
        return capacitance_matrix(shell, relative_permittivity=eps, conductors={"s": shell.boundary["left"]},
                                  coordinate_system=AXI, open_boundary="right", element_order=2)[0, 0]

    value, slope = jax.value_and_grad(c_open)(jax.numpy.asarray(3.0))
    assert abs(float(slope)*3.0/float(value) - 1) < 1e-12


def test_default_is_p1_and_bad_orders_are_refused():
    mesh = _coax_mesh(1e-3, 3e-3, 1e-3, 3)
    kwargs = dict(relative_permittivity=2.0, conductors={"inner": (mesh.boundary["left"], 1.0)},
                  ground=mesh.boundary["right"])
    for system in ("cartesian", AXI):
        default = solve_electrostatics(mesh, coordinate_system=system, **kwargs)
        explicit = solve_electrostatics(mesh, coordinate_system=system, element_order=1, **kwargs)
        assert np.array_equal(default.electric_potential, explicit.electric_potential)
        assert np.array_equal(default.residual_charge if system == AXI else default.residual_charge_per_depth,
                              explicit.residual_charge if system == AXI else explicit.residual_charge_per_depth)
    for bad in (0, 3, True, 2.0, "2"):
        with pytest.raises(ValueError, match="element_order must be 1"):
            solve_electrostatics(mesh, element_order=bad, **kwargs)
        with pytest.raises(ValueError, match="element_order must be 1"):
            capacitance_matrix(mesh, relative_permittivity=2.0, conductors={"inner": mesh.boundary["left"]},
                               ground=mesh.boundary["right"], element_order=bad)
