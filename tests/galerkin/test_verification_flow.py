# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Verification collection, flow.

The problems, their published values and the criteria with every verdict are in
docs/packages/galerkin/verification_collection.md. The code is the example itself. These tests run its short
ladder (--quick) with the coarser bounds registered for the test suite.
"""
import numpy as np

import verification_skewed_cavity as skewed_cavity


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
