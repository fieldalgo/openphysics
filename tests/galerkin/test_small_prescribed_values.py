# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Checks that compare two given values do not lose their meaning in small units.

Two tags of a 1 nm square meet at a corner. Before the fix the corner's two displacements counted as equal
when they differed by less than 1e-12 m, a thousandth of the part, and the first one was kept without a word.
The tolerance is now relative to the largest given value where that is below 1; above 1 it is unchanged.
Checked: a difference that is 1e-3 of the largest given value is refused at every size, a difference at
rounding level is accepted.
"""
import numpy as np
import pytest

from galerkin.elasticity import solve_elasticity
from galerkin.mesh import rectangle_mesh
from galerkin.thermal import solve_steady_heat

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
@pytest.mark.parametrize("rise", SCALES)
def test_two_temperatures_of_one_corner(rise, order):
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    # 1e-3 of a 1e-9 K rise is 1e-12 K, the old tolerance itself, so the difference is 0.9e-3 of the rise
    solve = lambda corner: solve_steady_heat(mesh, thermal_conductivity=1.0, element_order=order,    # noqa: E731
        prescribed_temperature={"bottom": 0.0, "top": rise, "left": lambda p: p[:, 1]*(rise - corner) + corner})
    with pytest.raises(ValueError, match="different value"):
        solve(0.9e-3*rise)
    assert np.isclose(np.max(solve(1e-14*rise).temperature), rise, rtol=1e-12, atol=0)
