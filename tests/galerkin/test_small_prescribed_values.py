# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Checks that compare two given values do not lose their meaning in small units.

Two tags of a 1 nm square meet at a corner. Before the fix the corner's two displacements counted as equal
when they differed by less than 1e-12 m, a thousandth of the part, and the first one was kept without a word.
Near 0 the tolerance is now relative to the extent of the mesh, at most 1 m.
Checked: a difference that is 1e-3 of the largest given value is refused at every size; a difference at
rounding level is accepted, also when it is the largest value given.
"""
import numpy as np
import pytest

from galerkin.elasticity import solve_elasticity
from galerkin.mesh import rectangle_mesh

SCALES = [1.0, 1e-3, 1e-9]


def _pull(size, order, corner):
    """A square pulled by 1e-3 of its size; the left side repeats the bottom's u_y at the corner as ``corner``."""
    mesh = rectangle_mesh(size, size, 2, 2)
    pull = 1e-3*size
    return solve_elasticity(mesh, youngs_modulus=200e9, poisson_ratio=0.3, plane="strain", element_order=order,
                            prescribed_displacement={("bottom", 1): 0.0, ("left", 0): 0.0, ("top", 1): pull,
                                                     ("left", 1): lambda p: p[:, 1]/size*(pull - corner) + corner})


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("size", SCALES)
def test_two_displacements_of_one_corner(size, order):
    with pytest.raises(ValueError, match="different value"):
        _pull(size, order, 1e-3*1e-3*size)
    result = _pull(size, order, 1e-14*1e-3*size)
    assert np.isclose(np.max(result.displacement[:, 1]), 1e-3*size, rtol=1e-12, atol=0)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("size", SCALES)
def test_rounding_noise_beside_zeros_is_accepted(size, order):
    """cos(pi/2) = 6.1e-17 where every other given displacement is 0: the same value (independent review, UN-1)."""
    result = solve_elasticity(rectangle_mesh(size, size, 2, 2), youngs_modulus=200e9, poisson_ratio=0.3, plane="strain",
                              element_order=order, traction={"top": (0.0, 1e6)},
                              prescribed_displacement={("bottom", 1): 0.0, ("left", 0): 0.0,
                                                       ("bottom", 0): lambda p: np.full(len(p), size*np.cos(np.pi/2))})
    assert np.max(result.displacement[:, 1]) > 0
