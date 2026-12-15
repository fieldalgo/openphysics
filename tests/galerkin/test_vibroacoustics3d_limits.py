# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Limits of the coupled solve against the uncoupled solvers (V5).

(a) A fluid of density 1e-9 kg/m^3 barely loads the solid: the displacement equals
``solve_structural_harmonic_3d`` on the solid alone. (b) With every solid node held, the interface is a rigid
wall: the pressure equals ``solve_acoustic_pressure_3d`` on the fluid alone.
"""
import numpy as np
import pytest

from galerkin.acoustics3d import solve_acoustic_pressure_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.structural_harmonic3d import solve_structural_harmonic_3d
from galerkin.vibroacoustics3d import solve_vibroacoustic_3d
from vibroacoustics3d_cases import ALUMINIUM, WATER, two_region_box

FREQUENCIES = [700.0, 2000.0]
CUT = 0.4


def match(nodes, other):
    """Index into ``other`` of each row of ``nodes`` (same coordinates up to 1e-12)."""
    lookup = {tuple(np.round(p, 12)): i for i, p in enumerate(other)}
    return np.array([lookup[tuple(np.round(p, 12))] for p in nodes])


def test_v5a_a_vanishing_fluid_leaves_the_structural_response():
    mesh = two_region_box(1.0, 0.3, 0.2, 10, 3, 2, CUT)
    solid_alone = box_mesh(CUT, 0.3, 0.2, 4, 3, 2)
    clamp = np.flatnonzero(np.abs(mesh.nodes[:, 0]) <= 1e-12)
    clamp_alone = np.flatnonzero(np.abs(solid_alone.nodes[:, 0]) <= 1e-12)
    load = dict(body_force_density=(0.3 + 0.2j, -1.0, 0.5j), mass_proportional_damping_coefficient=2.0,
                stiffness_proportional_damping_coefficient=1e-6)
    coupled = solve_vibroacoustic_3d(
        mesh, frequency=FREQUENCIES, solid_region_names=["solid"],
        mass_density={"solid": ALUMINIUM["mass_density"], "fluid": 1e-9},
        youngs_modulus=ALUMINIUM["youngs_modulus"], poisson_ratio=ALUMINIUM["poisson_ratio"],
        speed_of_sound=WATER["speed_of_sound"], prescribed_displacement={(int(n), a): 0.0 for n in clamp for a in range(3)},
        traction={"y1_solid": (0.0, 2.0 - 1.0j, 1.0)}, **load)
    alone = solve_structural_harmonic_3d(
        solid_alone, frequency=FREQUENCIES, youngs_modulus=ALUMINIUM["youngs_modulus"],
        poisson_ratio=ALUMINIUM["poisson_ratio"], mass_density=ALUMINIUM["mass_density"],
        prescribed_displacement={(int(n), a): 0.0 for n in clamp_alone for a in range(3)},
        traction={"y1": (0.0, 2.0 - 1.0j, 1.0)}, **load)
    where = match(solid_alone.nodes, mesh.nodes)
    for j, hz in enumerate(FREQUENCIES):
        reference = alone.displacement[j]
        difference = np.max(np.abs(coupled.displacement[j][where] - reference)) / np.max(np.abs(reference))
        print(f"V5a {hz:g} Hz: {difference:.3e}")
        assert difference <= 1e-6


@pytest.mark.parametrize("order", [1, 2])
def test_v5b_a_held_solid_is_a_rigid_wall(order):
    linear = two_region_box(1.0, 0.3, 0.2, 10, 3, 2, CUT)
    block = box_mesh(1.0 - CUT, 0.3, 0.2, 6, 3, 2)
    fluid_linear = Mesh3D(block.nodes + [CUT, 0.0, 0.0], block.tets, tagged_faces=block.tagged_faces)
    mesh = linear if order == 1 else QuadraticMesh3D(linear)
    fluid_alone = fluid_linear if order == 1 else QuadraticMesh3D(fluid_linear)
    solid_nodes = np.unique(mesh.tets[np.asarray(linear.regions) == 0])
    acoustic = dict(outward_normal_velocity={"x1_fluid": 1e-3 - 2e-3j},
                    specific_acoustic_impedance={"y1_fluid": 9e5 + 4e5j})
    coupled = solve_vibroacoustic_3d(
        mesh, frequency=FREQUENCIES, solid_region_names=["solid"],
        mass_density={"solid": ALUMINIUM["mass_density"], "fluid": WATER["mass_density"]},
        youngs_modulus=1e6 * ALUMINIUM["youngs_modulus"], poisson_ratio=ALUMINIUM["poisson_ratio"],
        speed_of_sound=WATER["speed_of_sound"],
        prescribed_displacement={(int(n), a): 0.0 for n in solid_nodes for a in range(3)}, **acoustic)
    where = match(fluid_alone.nodes, mesh.nodes)
    for j, hz in enumerate(FREQUENCIES):
        reference = solve_acoustic_pressure_3d(
            fluid_alone, frequency=hz, mass_density=WATER["mass_density"], speed_of_sound=WATER["speed_of_sound"],
            outward_normal_velocity={"x1": 1e-3 - 2e-3j}, specific_acoustic_impedance={"y1": 9e5 + 4e5j}).acoustic_pressure
        difference = np.max(np.abs(coupled.acoustic_pressure[j][where] - reference)) / np.max(np.abs(reference))
        print(f"V5b P{order} {hz:g} Hz: {difference:.3e}")
        assert difference <= 1e-9
