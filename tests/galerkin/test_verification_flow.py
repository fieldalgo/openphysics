# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Verification collection, flow.

The problems, their published values and the criteria with every verdict are in
docs/packages/galerkin/verification_collection.md. The code is the example itself. These tests run its short
ladder (--quick) with the coarser bounds registered for the test suite.
"""
import numpy as np

import verification_backward_step as backward_step
import verification_skewed_cavity as skewed_cavity
import verification_triangular_cavity as triangular_cavity


def test_skewed_cavity_short_ladder():
    """Erturk and Dursun, 45 degrees, Re = 100: the stream function's minimum within 3 % on the short ladder."""
    name = "psi, 45 deg, Re = 100"
    values = [skewed_cavity.solve(n, skewed_cavity.CI_CASES)[name] for n in skewed_cavity.CI_LADDER]
    print("skewed cavity:", values)
    published = skewed_cavity.REFERENCE[name][0]
    assert abs(values[-1] - published) <= 0.03*abs(published)


def test_skewed_cavity_mesh_has_no_triangle_on_the_walls_alone():
    for angle in (30, 45):
        mesh = skewed_cavity.cavity_mesh(8, angle)
        wall = np.zeros(mesh.num_nodes, dtype=bool)
        wall[np.concatenate(list(mesh.boundary.values()))] = True
        assert not np.any(wall[mesh.triangles].all(axis=1))
        assert np.isclose(mesh.areas().sum(), np.sin(np.radians(angle)))


def test_triangular_cavity_short_ladder():
    """Erturk and Gokcol, Re = 100: the stream function at the eddy's centre within 3 % on the short ladder."""
    values = [triangular_cavity.solve(n, (100,))["psi, Re = 100"] for n in triangular_cavity.CI_LADDER]
    print("triangular cavity:", values)
    assert abs(values[-1] + 0.2482) <= 0.03*0.2482


def test_triangular_cavity_mesh_has_no_triangle_on_the_walls_alone():
    mesh = triangular_cavity.cavity_mesh(14)
    wall = np.zeros(mesh.num_nodes, dtype=bool)
    wall[np.concatenate(list(mesh.boundary.values()))] = True
    assert not np.any(wall[mesh.triangles].all(axis=1))
    assert np.isclose(mesh.areas().sum(), 3*np.sqrt(3.0))


def test_backward_step_coarse():
    """Gartling's three lengths as quoted, on ten elements over the height: 5 %."""
    values = backward_step.solve(backward_step.CI_LADDER[-1])
    print("backward step:", values)
    for name, (published, _) in backward_step.REFERENCE.items():
        assert abs(values[name] - published) <= 0.05*published
