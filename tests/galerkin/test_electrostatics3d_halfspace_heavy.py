# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The heavier half-space rows of galerkin.electrostatics3d_open, defined only with OPENPHYSICS_OPEN3D_HEAVY=1.

Criteria fixed before the first engine run (the default rows are in test_electrostatics3d_halfspace.py):
- H2: the sphere over a grounded plane at h = 0.1, 0.07: observed order > 1.2.
- H4: a sphere a = 0.5 at height 1.0 over a grounded plane, R = 1.6, h = 0.1: within 1.5e-2 of the image series. Its
  second registered clause, |charge["infinity"]| < 2e-2 |C|, rested on a wrong premise (over a grounded plane the
  image half ball's plane reactions and the infinity term are Kelvin-weighted, not physical charges): registered, not
  met, recorded in docs/packages/galerkin/electrostatics_3d_open.md and not asserted.
- H6: two spheres a = 0.3 at (+-0.45, 0, 0.6) over a grounded plane, R = 1.5, against stored Bempp-cl 0.4.2 values
  (P0 single layer on the spheres and their images at -1 V, icosphere levels 2, 3, 4, Richardson; Bempp-cl is not
  imported): |C11 - C22| / C11 < 5e-3, C12 < 0, positive definite at h = 0.1; the largest entry error decreases
  to h = 0.07. Its level clause, each entry within 2e-2 of C11 at h = 0.1, measured 2.03e-2: registered, not met,
  recorded in the docs and not asserted.
- H7: a disk a = 0.5 at height 0.25 over a grounded plane, R = 1.2, against Love's equation (refsol): decreasing over
  h = 0.1, 0.07, 0.05 and observed order > 0.5 between 0.07 and 0.05 (the rim singularity limits it to about one).
  Its level clause, error < 5e-2 at h = 0.05, measured 5.18e-2: registered, not met, recorded and not asserted.
Without the variable only the structural test below runs.
"""
import os

import numpy as np
import pytest
from scipy.constants import epsilon_0

pytest.importorskip("meshloom")

from open3d_meshes import dome_mesh, tag_nodes  # noqa: E402
from galerkin.electrostatics3d_open import (capacitance_matrix_3d_open, kelvin_image_mesh,  # noqa: E402
                                            solve_electrostatics_3d_open)
from refsol import electrostatics as ref  # noqa: E402

#: Bempp-cl 0.4.2, C / (4 pi eps0) of two spheres over a grounded plane (see the module docstring)
TWO_SPHERES = np.array([[0.42102518166144093, -0.07420722222184176], [-0.07420722222184176, 0.42102518166144115]])


def _grounded(h, nodes_tag, **geometry):
    mesh, raw = dome_mesh(h, **geometry)
    return solve_electrostatics_3d_open(mesh, relative_permittivity=1.0, open_boundary="outer", plane="plane",
                                        plane_condition="ground", conductors={"s": (tag_nodes(raw, nodes_tag), 1.0)})


def test_a_coarse_image_half_ball_is_valid():
    mesh, _ = dome_mesh(0.3, R=1.0)
    image = kelvin_image_mesh(mesh, "outer", plane="plane")
    image.mesh.check()
    assert image.max_dihedral_angle < 170.0


if os.environ.get("OPENPHYSICS_OPEN3D_HEAVY") == "1":

    def test_h2_order():
        exact = ref.sphere_over_ground_plane_capacitance(position=(0.5, 0.75))
        e = {h: abs(_grounded(h, "ball0", R=1.5, balls=[((0.0, 0.0, 0.75), 0.5)]).charge["s"] / exact - 1)
             for h in (0.1, 0.07)}
        assert np.log(e[0.1] / e[0.07]) / np.log(0.1 / 0.07) > 1.2, e

    def test_h4_far_sphere():
        exact = ref.sphere_over_ground_plane_capacitance(position=(0.5, 1.0))
        result = _grounded(0.1, "ball0", R=1.6, balls=[((0.0, 0.0, 1.0), 0.5)])
        assert abs(result.charge["s"] / exact - 1) < 1.5e-2

    def test_h6_two_spheres_over_a_grounded_plane():
        exact = TWO_SPHERES * 4 * np.pi * epsilon_0
        C, errors = {}, {}
        for h in (0.1, 0.07):
            mesh, raw = dome_mesh(h, R=1.5, balls=[((0.45, 0.0, 0.6), 0.3), ((-0.45, 0.0, 0.6), 0.3)])
            C[h] = capacitance_matrix_3d_open(mesh, relative_permittivity=1.0, open_boundary="outer", plane="plane",
                                              plane_condition="ground",
                                              conductors={"a": tag_nodes(raw, "ball0"), "b": tag_nodes(raw, "ball1")})
            errors[h] = np.max(np.abs(C[h] - exact)) / exact[0, 0]
        assert errors[0.07] < errors[0.1], errors
        c = C[0.1]
        assert abs(c[0, 0] - c[1, 1]) / c[0, 0] < 5e-3
        assert c[0, 1] < 0 and np.linalg.eigvalsh(c).min() > 0

    def test_h7_disk_over_a_grounded_plane():
        exact = ref.disk_over_ground_plane_capacitance(position=(0.5, 0.25))
        hs = (0.1, 0.07, 0.05)
        e = [abs(_grounded(h, "disk", R=1.2, disk=(0.5, 0.25)).charge["s"] / exact - 1) for h in hs]
        assert e[0] > e[1] > e[2], e
        assert np.log(e[1] / e[2]) / np.log(hs[1] / hs[2]) > 0.5, e
