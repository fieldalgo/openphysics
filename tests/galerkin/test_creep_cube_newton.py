# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Registered criterion 6 of the creep step on the six-tetrahedron cube: global Newton order.

Kept apart from test_creep.py so that it can be kept or removed on its own. It does not meet the
registered criterion (last two observed orders 1.17 and 2.09 against >= 1.8); the criterion is
left as registered and the outcome awaits a decision (docs/packages/galerkin/creep.md).
"""
from galerkin.mesh3d import box_mesh

from test_creep import assert_quadratic, newton_history


def test_global_newton_converges_quadratically_on_a_six_tetrahedron_cube():
    assert_quadratic(newton_history(box_mesh(1e-3, 1e-3, 1e-3, 1, 1, 1)))
