# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Section resultants of an isotropic solve whose thermal strain is given per tetrahedron.

The section once used expansion times temperature change instead of the given strain; the criteria (S1-S5) were
registered before the fix."""
import numpy as np
import pytest

from galerkin import box_mesh
from galerkin.anisotropic_material import isotropic_elasticity_tensor
from galerkin.mesh3d import Mesh3D
from galerkin.thermoelasticity3d import ThermoelasticOperator3D, solve_thermoelasticity_3d

MODULI = dict(youngs_modulus=1e9, poisson_ratio=.3)
CUT = dict(position=(.45, .5, .55), outward_normal=(.3, -.5, .8))


def loaded():
    """A two-material cube with an uneven strain, held below and loaded on top."""
    box = box_mesh(1., 1., 1., 3, 3, 3)
    centres = box.nodes[box.tets].mean(axis=1)
    mesh = Mesh3D(box.nodes, box.tets, tagged_faces=box.tagged_faces, regions=(centres[:, 0] > .5).astype(int),
                  region_names=["a", "b"])
    held = {(int(i), k): 0. for i in np.unique(box.tagged_faces["z0"]) for k in range(3)}
    young, poisson = {"a": 1e9, "b": 7e9}, {"a": .3, "b": .2}
    return mesh, young, poisson, dict(prescribed_displacement=held, traction={"z1": (1e5, -2e5, 3e5)},
                                      body_force_density=(1e4, 2e4, -3e4))


def cut_moments(mesh, stress, position, outward_normal):
    """Force and moment about ``position`` of constant element stresses, from separately cut polygons."""
    n = np.array(outward_normal) / np.linalg.norm(outward_normal)
    first = np.cross(n, [1., 0, 0])
    first /= np.linalg.norm(first)
    second, force, moment = np.cross(n, first), np.zeros(3), np.zeros(3)
    for corners, sigma in zip(mesh.nodes[mesh.tets] - position, stress):
        height = corners @ n
        points = np.array([(a * hb - b * ha) / (hb - ha) for i, (a, ha) in enumerate(zip(corners, height))
                           for b, hb in list(zip(corners, height))[i + 1:] if ha * hb < 0])
        if len(points) < 3:
            continue
        flat = (points - points.mean(axis=0)) @ np.column_stack([first, second])
        order = np.argsort(np.arctan2(flat[:, 1], flat[:, 0]))
        ring = points[order]
        for b, c in zip(ring[1:-1], ring[2:]):
            area = np.linalg.norm(np.cross(b - ring[0], c - ring[0])) / 2
            pull = sigma @ n * area
            force += pull
            moment += np.cross((ring[0] + b + c) / 3, pull)
    return force, moment


@pytest.mark.parametrize("operator", [False, True])
def test_s1_a_clamped_cube_carries_its_element_stress(operator):
    mesh = box_mesh(1., 1., 1., 2, 2, 2)
    held = {(i, k): 0. for i in range(mesh.num_nodes) for k in range(3)}
    heat = dict(temperature=np.full(mesh.num_nodes, 300.), stress_free_temperature=300.,
                linear_expansion_coefficient=1e-5, thermal_strain=np.full(mesh.num_tets, 1e-3))
    result = (ThermoelasticOperator3D(mesh, prescribed_displacement=held, **MODULI).solve(**heat) if operator
              else solve_thermoelasticity_3d(mesh, prescribed_displacement=held, **MODULI, **heat))
    np.testing.assert_allclose(result.stress, np.broadcast_to(-2.5e6 * np.eye(3), result.stress.shape), atol=1e-11 * 2.5e6)
    cut = result.section_resultant(position=(.5, .5, .4), outward_normal=(0, 0, 1.))
    np.testing.assert_allclose(cut.force, [0, 0, -2.5e6 * cut.area], atol=1e-11 * 2.5e6)


def test_s2_s5_an_uneven_strain_against_separate_cuts_and_the_tensor_path():
    mesh, young, poisson, common = loaded()
    strain = np.random.default_rng(2).uniform(-1e-3, 1e-3, mesh.num_tets)
    common.update(temperature=300 + 50 * mesh.nodes[:, 0], stress_free_temperature=293.,
                  linear_expansion_coefficient=2e-5, thermal_strain=strain)
    result = solve_thermoelasticity_3d(mesh, youngs_modulus=young, poisson_ratio=poisson, **common)
    cut = result.section_resultant(**CUT)
    force, moment = cut_moments(mesh, result.stress, **CUT)
    np.testing.assert_allclose(cut.force, force, atol=1e-9 * np.abs(force).max())
    np.testing.assert_allclose(cut.moment, moment, atol=1e-9 * np.abs(moment).max())
    tensors = {k: isotropic_elasticity_tensor(youngs_modulus=young[k], poisson_ratio=poisson[k]) for k in young}
    other = solve_thermoelasticity_3d(mesh, elasticity_tensor=tensors, **common).section_resultant(**CUT)
    np.testing.assert_allclose(cut.force, other.force, atol=1e-11 * np.abs(force).max())
    np.testing.assert_allclose(cut.moment, other.moment, atol=1e-11 * np.abs(moment).max())


@pytest.mark.parametrize("uneven", [0., 60.])
def test_s3_the_strain_of_the_mean_temperature_differs_only_by_the_variation_inside_elements(uneven):
    mesh, young, poisson, common = loaded()
    temperature, alpha = 350 + uneven * mesh.nodes[:, 0], 2e-5
    mean = temperature[mesh.tets].mean(axis=1) - 293.
    common.update(youngs_modulus=young, poisson_ratio=poisson, temperature=temperature, stress_free_temperature=293.,
                  linear_expansion_coefficient=alpha)
    pointwise = solve_thermoelasticity_3d(mesh, **common)
    given = solve_thermoelasticity_3d(mesh, thermal_strain=alpha * mean, **common)
    difference = pointwise.section_resultant(**CUT).force - given.section_resultant(**CUT).force
    # what remains is -E/(1 - 2 nu) alpha (T(x) - mean T) on the cut, integrated here on the same polygons
    bulk = np.array([1e9 / .4, 7e9 / .6])[mesh.regions]
    n = np.array(CUT["outward_normal"]) / np.linalg.norm(CUT["outward_normal"])
    expected = np.zeros(3)
    for i, tet in enumerate(mesh.tets):
        # T is linear along x: its moment on the cut of one element is the area times its centroid's x
        unit = np.eye(3)[None] * bulk[i] * alpha
        one = Mesh3D(mesh.nodes, mesh.tets[i:i + 1])
        force, _ = cut_moments(one, unit, **CUT)
        if np.any(force):
            _, moment = cut_moments(one, unit, **CUT)
            size = force @ n
            centroid = np.array(CUT["position"]) + np.cross(n, moment) / size
            expected -= force * (350 + uneven * centroid[0] - 293. - mean[i])
    scale = np.abs(given.section_resultant(**CUT).force).max()
    np.testing.assert_allclose(difference, expected, atol=1e-9 * scale)
    if not uneven:
        assert np.abs(difference).max() <= 1e-11 * scale
