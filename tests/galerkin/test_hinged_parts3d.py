# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Piezoelectric, compliance and rotating solves of parts that hang on the rest along a line or at a point.

Registered on 2026-12-23. The elastic stiffness leaves such a part free. The first two refuse it. A spin can hold it, like
a hinged blade; its frequencies are then those of a rigid pendulum: with the hinge at distance e from the axis, the
centre of mass at r from the hinge, mass m and inertia I about the hinge, omega^2 = Omega^2 m e r / I for a hinge along
the axis and Omega^2 (m e r + m r^2) / I for one across it (a cube: its own inertia drops out of the difference).
"""
import numpy as np
import pytest

from galerkin import Mesh3D, QuadraticMesh3D
from galerkin.piezoelectric3d import solve_piezoelectric_3d, solve_piezoelectric_harmonic_3d
from galerkin.rotating_modes3d import campbell_diagram_3d, critical_speeds_3d, solve_rotating_modes_3d
from galerkin.topology_optimization3d import evaluate_compliance_3d, optimize_compliance_3d
from test_parts_held3d import CORNER, EDGE, ELASTIC, RING, clamp

FREE = {"edge": (EDGE, "1 free motion "), "corner": (CORNER, "3 free motions ")}
C = np.diag([8e10] * 3 + [3e10] * 3) + np.pad(np.full((3, 3), 6e10), (0, 3))
E = np.zeros((3, 6))
E[2] = [-5.0, -5.0, 15.0, 0.0, 0.0, 0.0]
PIEZO = dict(elasticity_tensor=C, piezoelectric_stress_coefficient=E, relative_permittivity=1000.0,
             electrodes={"a": ("held", 0.0)}, prescribed_displacement={"held": (0.0, 0.0, 0.0)})
SPIN = dict(**ELASTIC, mass_density=2700.0, rotation_axis=(0.0, 0.0, 1.0), position=(0.0, 0.0, 0.0))


def scaled(mesh, factor):
    return Mesh3D(mesh.nodes * factor, mesh.tets, mesh.boundary, tagged_faces=mesh.tagged_faces)


def renumbered(mesh, seed):
    order = np.random.default_rng(seed).permutation(mesh.num_nodes)
    new = np.argsort(order)
    return Mesh3D(mesh.nodes[order], new[mesh.tets], {k: new[v] for k, v in mesh.boundary.items()},
                  tagged_faces={k: new[v] for k, v in mesh.tagged_faces.items()})


@pytest.mark.parametrize("size", [1e-9, 1e-6, 1e-3, 1.0, 1e3])
@pytest.mark.parametrize("name", FREE)
def test_the_piezoelectric_and_compliance_solves_refuse_a_hanging_part(name, size):
    mesh, free = scaled(FREE[name][0], size / 1e-3), FREE[name][1]
    for traction in ({}, {"far": (0.0, 0.0, 1e6)}, {"far": (1e6, 0.0, 0.0)}):
        for order in (1, 2):
            with pytest.raises(ValueError, match=free):
                solve_piezoelectric_3d(mesh, **PIEZO, traction=traction, element_order=order)
    with pytest.raises(ValueError, match=free):
        solve_piezoelectric_harmonic_3d(mesh, **PIEZO, mass_density=7500.0, frequency=[0.0], traction={"far": (1e6, 0.0, 0.0)})
    for traction in ({"far": (0.0, 0.0, 1e6)}, {"far": (1e6, 0.0, 0.0)}):
        with pytest.raises(ValueError, match=free):
            optimize_compliance_3d(mesh, **ELASTIC, prescribed_displacement=clamp(mesh, "held"), traction=traction,
                                   volume_fraction=0.5, filter_radius=0.4 * size, iteration_limit=3)


def test_a_part_held_by_two_hinges_is_solved():
    traction = {"far": (0.0, 1e5, 0.0)}
    assert 0 < np.abs(solve_piezoelectric_3d(RING, **PIEZO, traction=traction).displacement).max() < 1e-7
    assert evaluate_compliance_3d(RING, **ELASTIC, prescribed_displacement=clamp(RING, "held"), traction=traction,
                                  design_density=np.ones(RING.num_tets), filter_radius=0.4e-3).compliance > 0
    # at a frequency the mass holds a hanging part
    moving = solve_piezoelectric_harmonic_3d(EDGE, **PIEZO, mass_density=7500.0, frequency=[1e5], traction=traction)
    assert np.isfinite(moving.displacement).all()


@pytest.mark.parametrize("axis, point, ratio", [((0.0, 0.0, 1.0), (0.0, 0.0, 0.0), np.sqrt(1.5)),
                                               ((1.0, -1.0, 0.0), (0.0, 0.0, 0.5e-3), 1.5)])
def test_a_spinning_part_on_an_edge_hinge_is_a_rigid_pendulum(axis, point, ratio):
    """Cubes of side a: e = sqrt(2) a, r = a / sqrt(2), I = 2 m a^2 / 3."""
    kw = {**SPIN, "rotation_axis": axis, "position": point}
    for speed in (1e3, 1e4):
        found = []
        for mesh in [EDGE] + [renumbered(EDGE, seed) for seed in range(7)]:
            result = solve_rotating_modes_3d(mesh, **kw, prescribed_displacement=clamp(mesh, "held"), angular_velocity=speed,
                                             mode_count=2)
            found.append(result.frequency)
            assert np.abs(result.displacement).max() < 1e-7 and np.abs(result.growth_rate).max() < 1e-6 * speed
        assert np.ptp(found, axis=0) == pytest.approx(0.0, abs=1e-6 * found[0][0])
        assert 2 * np.pi * found[0][0] == pytest.approx(ratio * speed, rel=1e-4)
    # sizes: the same ratio at the same rim speed, and with ten-node tetrahedra
    for size in (1e-9, 1e-6, 1.0, 1e3):
        mesh = scaled(EDGE, size / 1e-3)
        result = solve_rotating_modes_3d(mesh, **{**kw, "position": np.array(point) * size / 1e-3}, angular_velocity=10.0 / size,
                                         prescribed_displacement=clamp(mesh, "held"))
        assert 2 * np.pi * result.frequency[0] == pytest.approx(ratio * 10.0 / size, rel=1e-4)
    fine = QuadraticMesh3D.from_mesh(EDGE)
    result = solve_rotating_modes_3d(fine, **kw, prescribed_displacement=clamp(fine, "held"), angular_velocity=1e4)
    assert 2 * np.pi * result.frequency[0] == pytest.approx(ratio * 1e4, rel=1e-3)


def test_a_spin_that_does_not_hold_a_part_is_refused():
    solve = dict(**SPIN, prescribed_displacement=clamp(EDGE, "held"))
    with pytest.raises(ValueError, match="1 free motion .* nothing holds at 0 rad/s"):
        solve_rotating_modes_3d(EDGE, **solve, angular_velocity=0.0)
    with pytest.raises(ValueError, match="nothing holds at 0 rad/s"):
        campbell_diagram_3d(EDGE, **solve, angular_velocity=[1e4, 0.0])
    with pytest.raises(ValueError, match="critical_speeds_3d starts from the solid at rest"):
        critical_speeds_3d(EDGE, **solve)
    with pytest.raises(ValueError, match="no static equilibrium at small displacements"):     # the axis is not in line with the hinge
        solve_rotating_modes_3d(EDGE, **{**solve, "position": (0.0, 1e-3, 0.0)}, angular_velocity=1e4)
    with pytest.raises(ValueError, match="turns a part .*3 free motions"):
        solve_rotating_modes_3d(CORNER, **SPIN, prescribed_displacement=clamp(CORNER, "held"), angular_velocity=1e4)
    # with the hinge on the axis the part can lag behind without a force: the stress stiffens it as much as the spin softens it
    with pytest.raises(ValueError, match="1 free motion .* nothing holds at 10000 rad/s"):
        solve_rotating_modes_3d(EDGE, **{**solve, "position": (1e-3, 1e-3, 0.0)}, angular_velocity=1e4)
    # a hinge along the radius: the spin does not turn a cube about it, but does not hold it either
    line = Mesh3D(EDGE.nodes[:, [2, 0, 1]] - np.array([0.0, 1e-3, 1e-3]), EDGE.tets, EDGE.boundary, tagged_faces=EDGE.tagged_faces)
    with pytest.raises(ValueError, match="1 free motion|turns a part"):
        solve_rotating_modes_3d(line, **{**SPIN, "position": (-5e-3, 0.0, 0.0)}, prescribed_displacement=clamp(line, "held"),
                                angular_velocity=1e4)
