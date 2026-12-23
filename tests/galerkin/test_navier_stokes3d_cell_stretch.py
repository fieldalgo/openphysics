# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The public stretched-cell measure of the 3D iterative flow solvers: the same function and limit as the GMRES stall
advice, checked on single tetrahedra whose edge ratio is known by hand."""

import numpy as np

from galerkin import navier_stokes3d
from galerkin import _navier_stokes3d_krylov as krylov
from galerkin.mesh3d import Mesh3D


def tet(nodes):
    return Mesh3D(np.asarray(nodes, float), np.array([[0, 1, 2, 3]]))


def test_cell_stretch_is_the_stall_advice_measure():
    assert navier_stokes3d.cell_stretch is krylov.cell_stretch
    assert navier_stokes3d.STRETCH_LIMIT == krylov.STRETCH_LIMIT == 4.0
    assert {"cell_stretch", "STRETCH_LIMIT"} <= set(navier_stokes3d.__all__)


def test_cell_stretch_on_tetrahedra_known_by_hand():
    regular = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
    assert abs(navier_stokes3d.cell_stretch(tet(regular)) - 1.0) < 1e-14
    # the corner tetrahedron of a box a x 1 x 1 with a = 10: longest edge sqrt(a^2 + 1), shortest 1
    flat = [[0, 0, 0], [10, 0, 0], [0, 1, 0], [0, 0, 1]]
    assert abs(navier_stokes3d.cell_stretch(tet(flat)) - np.sqrt(101.0)) < 1e-12
