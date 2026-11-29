# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Analytical bending and force transfer between bonded thermoelastic layers."""
import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d


BOND = ("lower_z1", "upper_z0")


def layer_pair(length, width, thicknesses, nx, ny, nz):
    lower, upper = (box_mesh(length, width, h, nx, ny, nz) for h in thicknesses)
    shift = lower.num_nodes
    faces = {"lower_" + tag: tris for tag, tris in lower.tagged_faces.items()}
    faces.update({"upper_" + tag: tris + shift for tag, tris in upper.tagged_faces.items()})
    return Mesh3D(np.vstack([lower.nodes, upper.nodes + [0, 0, thicknesses[0]]]),
                  np.vstack([lower.tets, upper.tets + shift]), regions=np.repeat([0, 1], [lower.num_tets, upper.num_tets]),
                  region_names=["lower", "upper"], tagged_faces=faces)


def test_two_layer_cantilever_curvature_and_tip_converge():
    length, width, thickness = 0.020, 0.0006, 0.0005  # m, thickness per layer
    young = np.array([70e9, 110e9])
    expansion = np.array([8e-6, 20e-6])
    rise = 40.0
    # epsilon_x = e0 - z*w''. Zero axial force and moment give the two
    # thickness integrals of E*(epsilon_x-alpha*delta_T) and z times that stress.
    z = np.array([-thickness, 0, thickness])
    area, moment, inertia = np.diff(z), np.diff(z**2)/2, np.diff(z**3)/3
    matrix = np.array([[young @ area, young @ moment], [young @ moment, young @ inertia]])
    thermal_stress = young * expansion * rise
    _, slope = np.linalg.solve(matrix, [thermal_stress @ area, thermal_stress @ moment])
    curvature = -slope
    tip = curvature * length**2 / 2
    errors = []
    for n in (3, 6, 12):
        mesh = layer_pair(length, width, [thickness, thickness], 20*n, 1, n)
        x = mesh.nodes[:, 0]
        # Suppress lateral motion for cylindrical bending. With nu=0 the
        # transverse thermal stress does not enter the axial constitutive law.
        representatives = np.unique(mesh.nodes, axis=0, return_index=True)[1]
        fixed = {(node, 1): 0.0 for node in representatives}
        fixed.update({(node, axis): 0.0 for node in representatives[x[representatives] == 0] for axis in (0, 2)})
        result = solve_thermoelasticity_3d(
            mesh, temperature=np.full(mesh.num_nodes, 300 + rise), stress_free_temperature=300.0,
            youngs_modulus=dict(zip(mesh.region_names, young)), poisson_ratio=0.0,
            linear_expansion_coefficient=dict(zip(mesh.region_names, expansion)), prescribed_displacement=fixed,
            bonded_interfaces=[BOND],
        )
        # The bond mid-surface has one trace on each layer. Sample one side
        # only, then fit over the middle half-span to exclude the end boundary layers.
        trace = mesh.boundary[BOND[0]]
        stations = np.unique(x[trace])
        w = np.array([result.displacement[trace[x[trace] == station], 2].mean() for station in stations])
        middle = (stations >= length/4) & (stations <= 3*length/4)
        measured_curvature = 2 * np.polyfit(stations[middle] - length/2, w[middle], 2)[0]
        errors.append(np.abs(np.array([measured_curvature/curvature, w[-1]/tip]) - 1))
    errors = np.asarray(errors)
    assert np.all(errors[1:] < errors[:-1]), errors
    assert np.all(errors[-1] < 0.02), errors


@pytest.mark.parametrize("n", [1, 3])
def test_exact_normal_and_shear_traction_transfer_on_each_trace(n):
    length, width = 0.04, 0.02
    mesh = layer_pair(length, width, [0.012, 0.008], 2*n, n, n)
    shear, normal = 3.0e4, -8.0e4  # Pa
    # Constant sigma_xz and sigma_zz need complementary shear tractions on the
    # x end faces, in addition to the shear and compression imposed on top.
    traction = {"upper_z1": (shear, 0, normal)}
    for layer in ("lower", "upper"):
        traction[layer + "_x0"] = (0, 0, -shear)
        traction[layer + "_x1"] = (0, 0, shear)
    result = solve_thermoelasticity_3d(
        mesh, temperature=np.full(mesh.num_nodes, 300.0), stress_free_temperature=300.0,
        youngs_modulus={"lower": 120e9, "upper": 70e9}, poisson_ratio=0.0, linear_expansion_coefficient=1e-5,
        prescribed_displacement={(node, axis): 0.0 for node in mesh.boundary["lower_z0"] for axis in range(3)},
        traction=traction, bonded_interfaces=[BOND],
    )
    exact_stress = np.array([[0, 0, shear], [0, 0, 0], [shear, 0, normal]])
    np.testing.assert_allclose(result.stress, np.broadcast_to(exact_stress, result.stress.shape), rtol=1e-10, atol=1e-6)
    for sign, tag in zip((1, -1), BOND):
        force = result.bond_force[mesh.boundary[tag]].sum(axis=0)
        np.testing.assert_allclose(force, sign * length * width * np.array([shear, 0, normal]), rtol=1e-10, atol=1e-10)


def test_equal_free_thermal_strain_with_an_interface_temperature_jump():
    mesh = layer_pair(0.04, 0.02, [0.012, 0.008], 4, 2, 2)
    # Distinct temperatures and coefficients give the same free strain on both
    # sides. Symmetry-plane supports admit the exact affine expansion.
    temperature = np.repeat([320.0, 310.0], mesh.num_nodes // 2)
    representatives = np.unique(mesh.nodes, axis=0, return_index=True)[1]
    fixed = {(node, axis): 0.0 for node in representatives for axis in range(3) if mesh.nodes[node, axis] == 0}
    result = solve_thermoelasticity_3d(
        mesh, temperature=temperature, stress_free_temperature=300.0,
        linear_expansion_coefficient={"lower": 1e-5, "upper": 2e-5}, youngs_modulus={"lower": 120e9, "upper": 70e9},
        poisson_ratio={"lower": 0.22, "upper": 0.28}, prescribed_displacement=fixed, bonded_interfaces=[BOND],
    )
    np.testing.assert_allclose(result.displacement, 2e-4 * mesh.nodes, rtol=1e-11, atol=1e-16)
    np.testing.assert_allclose(result.stress, 0, atol=1e-5)
    np.testing.assert_allclose(result.bond_force, 0, atol=1e-9)
