# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""LockingWarning of the piezoelectric modes and harmonic response on linear tetrahedra, against ten-node ones on the same mesh."""
import warnings

import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.piezoelectric3d import solve_piezoelectric_harmonic_3d, solve_piezoelectric_modes_3d
from galerkin.structural_modes3d import LockingWarning

H = 1e-3
C = np.diag([6e10]*3 + [2.6e10, 2.6e10, 3e10])
C[:3, :3] += 7.8e10
MATERIAL = dict(elasticity_tensor=C, piezoelectric_stress_coefficient=np.array(
    [[0, 0, 0, 0, 12.7, 0], [0, 0, 0, 12.7, 0, 0], [-5.2, -5.2, 15.1, 0, 0, 0]]), relative_permittivity=700.0, mass_density=7500.0)
STRIP = dict(prescribed_displacement={"x0": (0, 0, 0)}, electrodes={"low": ("z0", 0.0), "high": ("z1", 0.0)})


def told(solve, *args, **kwargs):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = solve(*args, **kwargs)
    return result, [str(w.message) for w in caught if w.category is LockingWarning]


def test_the_modes_of_a_strip():
    mesh = box_mesh(8*H, H, H, 16, 2, 2)
    stiff, [said] = told(solve_piezoelectric_modes_3d, mesh, **MATERIAL, **STRIP, mode_count=2)
    right, none = told(solve_piezoelectric_modes_3d, mesh, **MATERIAL, **STRIP, mode_count=2, element_order=2)
    assert stiff.frequency[0] > 1.2*right.frequency[0] and "element_order=2" in said and not none


def test_the_response_of_a_strip_below_its_first_frequency():
    mesh = box_mesh(8*H, H, H, 16, 2, 2)
    drive = dict(prescribed_displacement=STRIP["prescribed_displacement"], electrodes=STRIP["electrodes"], traction={"x1": (0, 0, 1e4)},
                 frequency=[2000.0, 3000.0])
    stiff, [said] = told(solve_piezoelectric_harmonic_3d, mesh, **MATERIAL, **drive)
    right, none = told(solve_piezoelectric_harmonic_3d, mesh, **MATERIAL, **drive, element_order=2)
    assert abs(stiff.displacement).max() < 0.7*abs(right.displacement).max()
    assert "2 of 2 frequencies" in said and "Use element_order=2" in said and not none
    assert told(solve_piezoelectric_harmonic_3d, mesh, **MATERIAL, **drive, mechanical_loss_factor=0.02)[1]


def test_a_plate_that_only_thickens_says_nothing():
    """Laterally rolled, 12 elements through: the first thickness mode is within 2 %; the rigid motion along z has no strain to judge."""
    mesh = box_mesh(H/4, H/4, H, 3, 3, 12)
    rolled = {tag: tuple(0 if i == axis else None for i in range(3)) for axis, name in enumerate("xy") for tag in (name + "0", name + "1")}
    held = dict(prescribed_displacement=rolled, electrodes=STRIP["electrodes"])
    linear, said = told(solve_piezoelectric_modes_3d, mesh, **MATERIAL, **held, mode_count=2)
    right, _ = told(solve_piezoelectric_modes_3d, mesh, **MATERIAL, **held, mode_count=2, element_order=2)
    assert linear.frequency[1] == pytest.approx(right.frequency[1], rel=0.02) and not said


def test_the_response_of_a_layer_on_a_soft_plate():
    """The voltage strains the layer evenly, with nearly all of the energy and of f.u: 2 % of it in the jumps, and a third of the bending missing."""
    box = box_mesh(8*H, H, H, 16, 2, 2)
    nodes = box.nodes*[1, 1, 1]
    nodes[np.isclose(nodes[:, 2], H/2), 2] = 0.3*H
    mesh = Mesh3D(nodes, box.tets, regions=(box.nodes[box.tets].mean(axis=1)[:, 2] > H/2).astype(int), region_names=["piezo", "plate"],
                  tagged_faces=box.tagged_faces)
    young, shear = 3e9, 3e9/2.7
    soft = np.diag([2*shear]*3 + [shear]*3)
    soft[:3, :3] += 0.35*young/(1.35*0.3)
    both = dict(elasticity_tensor={"piezo": C, "plate": soft}, mass_density=7500.0, relative_permittivity={"piezo": 700.0, "plate": 4.0},
                piezoelectric_stress_coefficient={"piezo": MATERIAL["piezoelectric_stress_coefficient"], "plate": np.zeros((3, 6))})
    middle = np.flatnonzero(np.isclose(nodes[:, 2], 0.3*H)).tolist()
    drive = dict(prescribed_displacement=STRIP["prescribed_displacement"], electrodes={"low": ("z0", 0.0), "high": (middle, 100.0)}, frequency=[500.0])
    stiff, [said] = told(solve_piezoelectric_harmonic_3d, mesh, **both, **drive)
    right, none = told(solve_piezoelectric_harmonic_3d, mesh, **both, **drive, element_order=2)
    assert abs(stiff.displacement[..., 2]).max() < 0.7*abs(right.displacement[..., 2]).max()
    assert "1 of 1 frequencies" in said and not none
