# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The finer meshloom rows of galerkin.electrostatics3d_open, defined only with OPENPHYSICS_OPEN3D_HEAVY=1.

Criteria fixed before the first engine run (the default rows are in test_electrostatics3d_open.py and
test_electrostatics3d_open_meshloom.py):
- K1: an isolated sphere a = 0.5, eps_r = 2, structured shells to R = 0.75, 1.0, 1.5 at n = 4, 8, 16: order
  > 1.8 between n = 8 and 16 at every R, error < 2e-3 at n = 16, spread of the n = 16 errors over R < 1e-3;
  K2 at n = 16: the open error below 0.05 of the grounded one; K8: the image centre value estimates the net
  charge to 1e-2 at n = 16.
- K3: the concentric pair against refsol's closed form: each entry within 2e-3 of the largest at n = 16,
  order of the largest entry error > 1.8 between n = 8 and 16.
- K4: the off-centre sphere error keeps decreasing from h = 0.1 to 0.07.
- K5: two spheres a = 0.5 at z = -0.75, 0.75 in R = 1.6 against refsol's bispherical series: each entry
  within 1.5e-2 of the largest diagonal entry at h = 0.1, the largest error smaller at 0.1 than at 0.2 and
  again at 0.07, |C11 - C22| / C11 < 5e-3 at h = 0.1, C12 < 0, positive definite. (About 150 s at h = 0.1
  with the default image layers, so not in the default run.)
- K6: the unequal pair's largest entry error decreases from h = 0.1 to 0.07.
- K7: the disk error decreases over h = 0.1, 0.07, 0.05 with observed order > 0.5 between 0.07 and 0.05 (the
  rim singularity limits it to about one; the gate is registered low).
- K10: the cube error decreases from h = 0.1 to 0.07.
Without the variable only the structural test below runs, so the file always collects a test.
"""
import os

import numpy as np
import pytest
from scipy.constants import epsilon_0

pytest.importorskip("meshloom")

from open3d_meshes import plc_mesh, region_nodes, shell_mesh, tag_nodes  # noqa: E402
from galerkin.electrostatics3d import capacitance_matrix_3d  # noqa: E402
from galerkin.electrostatics3d_open import (capacitance_matrix_3d_open, kelvin_image_mesh,  # noqa: E402
                                            solve_electrostatics_3d_open)
from refsol import electrostatics as ref  # noqa: E402

FOUR_PI_E = 4 * np.pi * epsilon_0
CUBE = 0.6606850021032148   # Bempp-cl 0.4.2, as in test_electrostatics3d_open_meshloom.py


def _single(h, nodes_tag, exact, **geometry):
    mesh, raw = plc_mesh(h, **geometry)
    result = solve_electrostatics_3d_open(mesh, relative_permittivity=1.0, open_boundary="outer",
                                          conductors={"s": (tag_nodes(raw, nodes_tag), 1.0)})
    return abs(result.charge["s"] / exact - 1)


def _pair_error(h, balls, R, exact):
    mesh, raw = plc_mesh(h, R=R, balls=balls)
    C = capacitance_matrix_3d_open(mesh, relative_permittivity=1.0, open_boundary="outer",
                                   conductors={"a": tag_nodes(raw, "ball0"), "b": tag_nodes(raw, "ball1")})
    return np.max(np.abs(C - exact)) / np.max(np.diag(exact))


def test_image_mesh_of_an_unstructured_sphere_is_valid():
    mesh, _ = plc_mesh(0.3, R=1.0, balls=[((0.0, 0.0, 0.0), 0.4)])
    image = kelvin_image_mesh(mesh, "outer")
    image.mesh.check()
    assert image.max_dihedral_angle < 170.0


if os.environ.get("OPENPHYSICS_OPEN3D_HEAVY") == "1":

    def _sphere_errors(R):
        exact = FOUR_PI_E * 2.0 * 0.5
        out = {}
        for n in (8, 16):
            mesh, _ = shell_mesh([0.5, R], n, ["air"])
            inner = np.unique(mesh.tagged_faces["inner"])
            result = solve_electrostatics_3d_open(mesh, relative_permittivity=2.0, open_boundary="outer",
                                                  conductors={"s": (inner, 1.0)})
            grounded = capacitance_matrix_3d(mesh, relative_permittivity=2.0, conductors={"s": inner},
                                             ground=np.unique(mesh.tagged_faces["outer"]))[0, 0]
            image = result.image
            estimate = FOUR_PI_E * 2.0 * image.radius * result.image_potential[image.center_node]
            out[n] = (abs(result.charge["s"] / exact - 1), abs(grounded / exact - 1),
                      abs(estimate / -result.charge["infinity"] - 1))
        return out

    def test_k1_k2_k8_isolated_sphere_on_structured_shells():
        finest = []
        for R in (0.75, 1.0, 1.5):
            e = _sphere_errors(R)
            assert np.log(e[8][0] / e[16][0]) / np.log(2.0) > 1.8, (R, e)
            assert e[16][0] < 2e-3, (R, e)
            assert e[16][0] < 0.05 * e[16][1], (R, e)
            assert e[16][2] < 1e-2, (R, e)
            finest.append(e[16][0])
        assert max(finest) - min(finest) < 1e-3, finest

    def test_k3_concentric_conductors_match_the_closed_form():
        exact = ref.open_shell_capacitance_matrix(position=(0.5, 0.75, 1.0), relative_permittivity=(3.0, 2.0))
        errors = {}
        for n in (8, 16):
            mesh, _ = shell_mesh([0.5, 0.75, 1.0, 1.5], n, ["gap", "shell", "out"])
            eps = mesh.by_region(np.array([{"gap": 3.0, "shell": 2.0, "out": 2.0}[k] for k in mesh.region_names]))
            conductors = {"inner": np.unique(mesh.tagged_faces["inner"]), "shell": region_nodes(mesh, "shell")}
            C = capacitance_matrix_3d_open(mesh, relative_permittivity=eps, conductors=conductors,
                                           open_boundary="outer")
            errors[n] = np.max(np.abs(C - exact)) / np.max(np.abs(exact))
        assert errors[16] < 2e-3, errors
        assert np.log(errors[8] / errors[16]) / np.log(2.0) > 1.8, errors

    def test_k4_offcentre_sphere_keeps_converging():
        e = [_single(h, "ball0", FOUR_PI_E * 0.5, R=1.2, balls=[((0.0, 0.0, 0.4), 0.5)]) for h in (0.1, 0.07)]
        assert e[1] < e[0], e

    def test_k5_two_equal_spheres_against_the_series():
        exact = ref.two_sphere_capacitance_matrix(position=(0.5, 0.5), length=1.5)
        scale = np.max(np.diag(exact))
        balls = [((0.0, 0.0, -0.75), 0.5), ((0.0, 0.0, 0.75), 0.5)]
        C = {}
        for h in (0.2, 0.1, 0.07):
            mesh, raw = plc_mesh(h, R=1.6, balls=balls)
            C[h] = capacitance_matrix_3d_open(mesh, relative_permittivity=1.0, open_boundary="outer",
                                              conductors={"a": tag_nodes(raw, "ball0"), "b": tag_nodes(raw, "ball1")})
        e = {h: np.max(np.abs(c - exact)) / scale for h, c in C.items()}
        assert e[0.1] < 1.5e-2 and e[0.1] < e[0.2] and e[0.07] < e[0.1], e
        c = C[0.1]
        assert abs(c[0, 0] - c[1, 1]) / c[0, 0] < 5e-3
        assert c[0, 1] < 0 and np.linalg.eigvalsh(c).min() > 0

    def test_k6_two_unequal_spheres_converge():
        exact = ref.two_sphere_capacitance_matrix(position=(0.5, 0.25), length=1.0)
        balls = [((0.0, 0.0, -0.4), 0.5), ((0.0, 0.0, 0.6), 0.25)]
        e = [_pair_error(h, balls, 1.3, exact) for h in (0.1, 0.07)]
        assert e[1] < e[0], e

    def test_k7_disk_converges_at_a_low_order():
        hs = (0.1, 0.07, 0.05)
        e = [_single(h, "disk", 8 * epsilon_0 * 0.5, R=1.0, disk=0.5) for h in hs]
        assert e[0] > e[1] > e[2], e
        assert np.log(e[1] / e[2]) / np.log(hs[1] / hs[2]) > 0.5, e

    def test_k10_cube_converges():
        e = [_single(h, "cube", FOUR_PI_E * CUBE, R=1.2, cube=1.0) for h in (0.1, 0.07)]
        assert e[1] < e[0], e
