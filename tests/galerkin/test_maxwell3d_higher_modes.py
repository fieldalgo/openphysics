# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``higher_mode_error`` of ``scattering_matrix_3d``: the higher modes on ports near a dielectric that fills half the width,
against mode matching with the same first-order port condition."""
import numpy as np
import pytest
from scipy.constants import speed_of_light

from galerkin.maxwell3d import scattering_matrix_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from partly_filled_guide import partly_filled_guide

A, B, CELL, EPS, FREQUENCY = 0.02, 0.008, 0.002, 6.0, 11e9
K0 = 2.0 * np.pi * FREQUENCY / speed_of_light


def solved(before, after, fill, order=2):
    """A slab 6 mm long over ``fill`` of the width, ``before`` and ``after`` cells of 2 mm from the ports."""
    cells = before + 3 + after
    mesh = box_mesh(A, B, cells * CELL, 10, 4, cells)
    x, _, z = mesh.nodes[mesh.tets].mean(axis=1).T
    slab = (x < fill * A) & (z > before * CELL) & (z < (before + 3) * CELL)
    mesh = Mesh3D(mesh.nodes, mesh.tets, regions=slab.astype(int), region_names=["air", "slab"], tagged_faces=mesh.tagged_faces)
    result = scattering_matrix_3d(mesh, frequency=FREQUENCY, relative_permittivity={"air": 1.0, "slab": EPS},
                                  port_faces=["z0", "z1"], element_order=order)
    here = (A, K0, EPS, 0.0, fill * A, before * CELL, 3 * CELL, after * CELL)
    return result, partly_filled_guide(*here), partly_filled_guide(*here, first_order_ports=True)


def test_the_solve_is_that_of_the_first_order_ports_and_the_estimate_its_modes():
    result, true, first_order = solved(2, 3, 0.5)
    s = result.scattering_parameter[:, 0]
    assert abs(s - first_order[:, 0]).max() < 0.02 < 0.2 < abs(s - true[:, 0]).max()      # not a matter of the mesh
    k = np.pi / A * np.arange(1, 6)                                                       # the modes up to 5.5 pi / a
    beta = np.sqrt(K0 ** 2 - k ** 2 + 0j)
    expected = abs(first_order[:, :5]) ** 2 @ (abs(beta - beta[0]) / (2.0 * beta[0].real))
    assert result.higher_mode_error[:, 0] == pytest.approx(expected, rel=0.05)
    assert not result.higher_mode_error.flags.writeable


@pytest.mark.parametrize("order", [1, 2])
def test_far_ports_and_an_even_slab_have_none(order):
    assert solved(1, 1, 1.0, order)[0].higher_mode_error.max() < 5e-3                      # the whole width, 2 mm away
    assert solved(12, 12, 0.5, order)[0].higher_mode_error.max() < 5e-3
