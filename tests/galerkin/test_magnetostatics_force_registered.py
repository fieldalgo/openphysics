# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The magnetic force under its pre-registered shell definition: a ring count of mesh edges.

Pre-registration (the coordinating session's lab record, 2026-12-07): g is 1 on the body's nodes, 0 at
``shell_layers`` or more rings of mesh edges away and linear in the ring count between; criterion 2 at
``shell_layers = 2``, criterion 3 against ``shell_layers = 4``; F1 on five levels, T1 on four, A1 and A2
on levels 1..8. These tests record that definition as it was registered. They are expected to fail
(F1 orders 1.67/1.80; T1, A1 and A2 finest errors above 2e-3) and are kept out of the gate batch;
the shipped thickness shell is judged in ``test_magnetostatics_force.py`` (post hoc).
"""
import numpy as np
import pytest
from scipy.constants import mu_0

from galerkin import _magnetostatics_force as mforce
from galerkin.mesh import disk_mesh
from galerkin.magnetostatics import magnetic_force, solve_magnetostatics

from magnetostatics_meshes import half_disk, refine
from test_magnetostatics_force import (A_MAG, MM, WIRE_CIRCLES, _wire_pair_base, _wire_solve, check,
                                       check_shells, cylinder_A, dipole_A, sphere_A, wire_force)

pytestmark = pytest.mark.slow


def ring_weight(nodes, triangles, inside, layers):
    """g = max(0, 1 - rings/layers): rings the graph distance (in mesh edges) from the body's nodes."""
    layers = int(round(layers))
    edges = np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]])
    neighbours = [[] for _ in range(len(nodes))]
    for a, b in edges:
        neighbours[a].append(b)
        neighbours[b].append(a)
    rings = np.full(len(nodes), layers, dtype=int)
    front = np.unique(triangles[inside])
    rings[front] = 0
    for ring in range(1, layers):
        front = np.array([n for f in front for n in neighbours[f] if rings[n] == layers], dtype=int)
        front = np.unique(front)
        rings[front] = ring
    return np.clip(1.0 - rings/layers, 0.0, 1.0)


@pytest.fixture
def rings(monkeypatch):
    """``thickness`` is read as the ring count."""
    monkeypatch.setattr(mforce, "shell_weight", ring_weight)


def test_f1_registered(rings):
    reference = wire_force()[0]
    mesh, two, four = _wire_pair_base(), [], []
    for level in range(5):
        if level:
            mesh = refine(mesh, WIRE_CIRCLES)
        result = _wire_solve(mesh)
        two.append(magnetic_force(result, body="w1", thickness=2).force_per_depth[0])
        four.append(magnetic_force(result, body="w1", thickness=4).force_per_depth[0])
    check(two, reference)
    check_shells(two, four, reference)


def test_t1_registered(rings):
    remanence, field, R = np.array([1.2, 0.0]), np.array([0.0, 0.1]), 10*MM
    reference = np.pi*A_MAG**2/mu_0*(remanence[0]*field[1] - remanence[1]*field[0])
    two, four = [], []
    for k in (1, 2, 4, 8):
        mesh = disk_mesh([A_MAG, R], [4*k, 8*k], 32*k, ["magnet", "air"])
        result = solve_magnetostatics(mesh, relative_permeability={"air": 1.0},
                                      permanent_magnet={"magnet": (remanence, 1.0)},
                                      prescribed_magnetic_vector_potential={"outer": lambda x, y: cylinder_A(
                                          x, y, remanence, 1.0) + field[0]*y - field[1]*x})
        two.append(magnetic_force(result, body="magnet", thickness=2).moment_per_depth)
        four.append(magnetic_force(result, body="magnet", thickness=4).moment_per_depth)
    check(two, reference)
    check_shells(two, four, reference)


def test_a1_registered():
    remanence, R = 1.2, 10*MM
    moment = 4/3*np.pi*A_MAG**3*remanence/mu_0
    reference = 4/3*np.pi*A_MAG**3*remanence**2/(18*mu_0) + mu_0*moment**2*(A_MAG**-3 - R**-3)/(12*np.pi)
    energies = []
    for k in (1, 2, 4, 8):
        mesh = half_disk([A_MAG, R], [4*k, 8*k], 32*k, ["magnet", "air"])
        result = solve_magnetostatics(mesh, relative_permeability={"air": 1.0},
                                      permanent_magnet={"magnet": ((0.0, remanence), 1.0)},
                                      coordinate_system="axisymmetric",
                                      prescribed_magnetic_vector_potential={"outer": lambda r, z: sphere_A(
                                          r, z, 0.0, remanence)})
        energies.append(result.magnetic_energy)
    check(energies, reference)


def test_a2_registered(rings):
    h, b, remanence = 4*MM, 3*MM, 1.2
    moment = 4/3*np.pi*A_MAG**3*remanence/mu_0
    reference = -3*mu_0*moment**2/(32*np.pi*h**4)
    two, four = [], []
    for k in (1, 2, 4, 8):
        mesh = half_disk([A_MAG, b], [4*k, 4*k], 32*k, ["magnet", "air"], zc=h)
        result = solve_magnetostatics(mesh, relative_permeability={"air": 1.0},
                                      permanent_magnet={"magnet": ((0.0, remanence), 1.0)},
                                      coordinate_system="axisymmetric",
                                      prescribed_magnetic_vector_potential={"outer": lambda r, z: sphere_A(
                                          r, z, h, remanence) + dipole_A(r, z, -h, moment)})
        two.append(magnetic_force(result, body="magnet", thickness=2).force[1])
        four.append(magnetic_force(result, body="magnet", thickness=4).force[1])
    check(two, reference)
    check_shells(two, four, reference)
