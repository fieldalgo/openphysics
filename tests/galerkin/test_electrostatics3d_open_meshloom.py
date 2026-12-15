# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.electrostatics3d_open on unstructured meshloom meshes, criteria fixed before the first engine run.

- K0d: translating the mesh by (3, -2, 5) and rotating it changes C by < 1e-10 relative (h = 0.2).
- K4: a sphere a = 0.5 at (0, 0, 0.4), off the centre of the open sphere R = 1.2: C within 1.5e-2 of
  4 pi eps0 a at h = 0.1, the error smaller at h = 0.1 than at 0.2, and below 0.1 of the error of the same
  mesh with the sphere grounded (galerkin.electrostatics3d). K8 there: the image centre value estimates the
  net charge to 1e-2.
- K5: two spheres a = 0.5 at z = -0.75, 0.75 in R = 1.6 against refsol's bispherical series: each entry
  within 1.5e-2 of the largest diagonal entry at h = 0.1, the largest error smaller at 0.1 than at 0.2,
  |C11 - C22| / C11 < 5e-3, C12 < 0, positive definite.
- K6: spheres 0.5 at z = -0.4 and 0.25 at z = 0.6 in R = 1.3: each entry within 2e-2 at h = 0.1.
- K7: a disk a = 0.5 (zero thickness, an interior facet) at the centre of R = 1: C within 5e-2 of 8 eps0 a at
  h = 0.1. The gate is low because the charge density is singular at the rim (r^-1/2), which limits the
  energy convergence to about first order in h.
- K10: a unit cube in R = 1.2 against the Bempp-cl 0.4.2 value C / (4 pi eps0 L) = 0.6606850021032148 (P0
  single layer on structured cube surfaces of 8, 16 and 32 squares per edge, Richardson extrapolated; stored
  value, Bempp-cl is not imported): within 3e-2 at h = 0.1.
The h = 0.07 (and disk 0.05) rows are in test_electrostatics3d_open_heavy.py.
"""
import numpy as np
import pytest
from scipy.constants import epsilon_0

pytest.importorskip("meshloom")

from open3d_meshes import plc_mesh, tag_nodes  # noqa: E402
from galerkin import Mesh3D  # noqa: E402
from galerkin.electrostatics3d import capacitance_matrix_3d  # noqa: E402
from galerkin.electrostatics3d_open import capacitance_matrix_3d_open, solve_electrostatics_3d_open  # noqa: E402
from refsol import electrostatics as ref  # noqa: E402

FOUR_PI_E = 4 * np.pi * epsilon_0
#: Bempp-cl 0.4.2, see the module docstring
CUBE = 0.6606850021032148


def _single(mesh, nodes):
    return solve_electrostatics_3d_open(mesh, relative_permittivity=1.0, conductors={"s": (nodes, 1.0)},
                                        open_boundary="outer")


@pytest.fixture(scope="module")
def offcentre():
    out = {}
    for h in (0.2, 0.1):
        mesh, raw = plc_mesh(h, R=1.2, balls=[((0.0, 0.0, 0.4), 0.5)])
        nodes = tag_nodes(raw, "ball0")
        grounded = capacitance_matrix_3d(mesh, relative_permittivity=1.0, conductors={"s": nodes},
                                         ground=tag_nodes(raw, "outer"))[0, 0]
        out[h] = (mesh, nodes, _single(mesh, nodes), grounded)
    return out


def test_k0d_moving_the_mesh_changes_nothing(offcentre):
    mesh, nodes, result, _ = offcentre[0.2]
    Q = np.array([[np.cos(0.7), -np.sin(0.7), 0], [np.sin(0.7), np.cos(0.7), 0], [0, 0, 1]])
    Q = Q @ np.array([[1, 0, 0], [0, np.cos(1.1), -np.sin(1.1)], [0, np.sin(1.1), np.cos(1.1)]])
    moved = Mesh3D(mesh.nodes @ Q.T + np.array([3.0, -2.0, 5.0]), mesh.tets, regions=mesh.regions,
                   region_names=mesh.region_names, tagged_faces=mesh.tagged_faces)
    C = capacitance_matrix_3d_open(moved, relative_permittivity=1.0, conductors={"s": nodes},
                                   open_boundary="outer")[0, 0]
    assert abs(C / result.charge["s"] - 1) < 1e-10


def test_k4_offcentre_sphere(offcentre):
    exact = FOUR_PI_E * 0.5
    error = {h: abs(r.charge["s"] / exact - 1) for h, (_, _, r, _) in offcentre.items()}
    assert error[0.1] < 1.5e-2 and error[0.1] < error[0.2], error
    _, _, result, grounded = offcentre[0.1]
    assert error[0.1] < 0.1 * abs(grounded / exact - 1)
    image = result.image
    estimate = FOUR_PI_E * image.radius * result.image_potential[image.center_node]
    assert abs(estimate / -result.charge["infinity"] - 1) < 1e-2
    total = sum(result.charge.values())
    assert abs(total) < 1e-10 * sum(abs(v) for v in result.charge.values())


def _pair(h, balls, R):
    mesh, raw = plc_mesh(h, R=R, balls=balls)
    conductors = {"a": tag_nodes(raw, "ball0"), "b": tag_nodes(raw, "ball1")}
    return capacitance_matrix_3d_open(mesh, relative_permittivity=1.0, conductors=conductors, open_boundary="outer")


def test_k5_two_equal_spheres_against_the_series():
    exact = ref.two_sphere_capacitance_matrix(position=(0.5, 0.5), length=1.5)
    scale = np.max(np.diag(exact))
    balls = [((0.0, 0.0, -0.75), 0.5), ((0.0, 0.0, 0.75), 0.5)]
    C = {h: _pair(h, balls, 1.6) for h in (0.2, 0.1)}
    error = {h: np.max(np.abs(c - exact)) / scale for h, c in C.items()}
    assert error[0.1] < 1.5e-2 and error[0.1] < error[0.2], error
    c = C[0.1]
    assert abs(c[0, 0] - c[1, 1]) / c[0, 0] < 5e-3
    assert c[0, 1] < 0 and np.linalg.eigvalsh(c).min() > 0


def test_k6_two_unequal_spheres_against_the_series():
    exact = ref.two_sphere_capacitance_matrix(position=(0.5, 0.25), length=1.0)
    C = _pair(0.1, [((0.0, 0.0, -0.4), 0.5), ((0.0, 0.0, 0.6), 0.25)], 1.3)
    assert np.max(np.abs(C - exact)) / np.max(np.diag(exact)) < 2e-2


def test_k7_disk_with_a_low_gate_for_the_rim_singularity():
    mesh, raw = plc_mesh(0.1, R=1.0, disk=0.5)
    result = _single(mesh, tag_nodes(raw, "disk"))
    assert abs(result.charge["s"] / (8 * epsilon_0 * 0.5) - 1) < 5e-2


def test_k10_unit_cube_against_the_stored_bempp_value():
    mesh, raw = plc_mesh(0.1, R=1.2, cube=1.0)
    result = _single(mesh, tag_nodes(raw, "cube"))
    assert abs(result.charge["s"] / (FOUR_PI_E * CUBE) - 1) < 3e-2
