# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Elements too deep below a fine contact surface: a rigid cylinder on a block whose surface always has 16 elements to the edge of the
contact. The largest pressure is compared with Hertz's for the force of the same solve, p0 = sqrt(F E*/(pi R))."""
import math
import warnings

import numpy as np
import pytest

from galerkin import Mesh, rectangle_mesh
from galerkin._contact_patch import below, patch_elements
from galerkin.contact2d import (CoarseContactWarning, ContactLoadStep2D, ContactPair2D, ContactPressureWarning, ElasticBody2D,
                                RigidSurface2D, solve_finite_strain_contact_2d, solve_frictionless_contact_2d)

R, H, NU = 60.0, 6.0, 0.3


def _pressed(depth, solve="linear", push=1/60, scale=1.0):
    """The largest pressure over Hertz's, and the categories of the warnings. depth: the height of the elements, all alike."""
    x = np.concatenate([np.arange(0.0, 1.6, 0.05), 1.6*1.4 ** np.arange(0, 5)])
    x = np.concatenate([-x[:0:-1], x])
    y = np.linspace(-H, 0.0, round(H/depth) + 1)
    unit = rectangle_mesh(1.0, 1.0, len(x) - 1, len(y) - 1)
    i, j = np.rint(unit.nodes*[len(x) - 1, len(y) - 1]).astype(int).T
    mesh = Mesh(np.stack([x[i], y[j]], 1)*scale, unit.triangles, boundary=unit.boundary, boundary_edges=unit.boundary_edges)
    held = {(int(k), c): 0.0 for k in np.flatnonzero(j == 0) for c in (0, 1)}
    angle = np.linspace(-2.0/R, 2.0/R, 321)
    punch = np.stack([R*np.sin(angle), R*(1 - np.cos(angle))], 1)*scale
    body = ElasticBody2D(mesh, youngs_modulus=1.0, poisson_ratio=NU, prescribed_displacement=held)
    pair = ContactPair2D((0, "top"), RigidSurface2D(punch, prescribed_displacement=(0.0, -push*scale)))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        if solve == "linear":
            result = solve_frictionless_contact_2d([body], [pair], plane="strain")
        else:
            result = solve_finite_strain_contact_2d([ContactLoadStep2D([body], [pair])]).steps[-1]
    surface = result.contact[0]
    force = np.linalg.norm(surface.contact_force_per_depth)
    hertz = math.sqrt(force/(1 - NU**2)/(math.pi*R*scale))
    return float(np.max(surface.contact_pressure))/hertz, {w.category for w in caught}


@pytest.mark.parametrize("solve", ["linear", "finite"])
def test_a_fine_surface_over_deep_elements_is_reported(solve):
    ratio, said = _pressed(0.2, solve)
    assert abs(ratio - 1) < 0.05 and not said
    ratio, said = _pressed(0.6, solve)
    assert 1.03 < ratio < 1.2 and said == {ContactPressureWarning}
    ratio, said = _pressed(1.5, solve)
    assert ratio > 1.3 and said == {CoarseContactWarning}


def test_a_whole_number_of_elements_is_at_its_limit_and_not_below():
    assert not below(3.0 * (1 - 1e-15), 3.0) and not below(5.999999999999998, 6.0) and below(2.999, 3.0)


def test_the_verdict_does_not_depend_on_the_length_unit():
    for depth, said in ((0.2, set()), (0.6, {ContactPressureWarning}), (1.5, {CoarseContactWarning})):
        assert all(_pressed(depth, scale=scale)[1] == said for scale in (1e-3, 1/25.4))


def _two(top, bottom, scale=1.0, master_elastic=True):
    """The pair check of a patch of half-width 1 on a line: elements of length ``top`` on the slave, ``bottom`` on the master."""
    def layer(size, z, out):
        x = np.linspace(-4.0, 4.0, round(8/size) + 1)
        unit = rectangle_mesh(1.0, 1.0, len(x) - 1, 40)
        i = np.rint(unit.nodes*[len(x) - 1, 40]).astype(int)
        points = np.stack([x[i[:, 0]], z + (i[:, 1]/40 - out)*4.0], 1)*scale
        return points, unit.triangles, np.asarray(unit.boundary_edges["bottom" if out == 0 else "top"])
    slave, master = layer(top, 0.0, 0), layer(bottom, 0.0, 1)
    nodes = np.unique(slave[2])
    pressure = np.sqrt(np.maximum(1 - (slave[0][nodes, 0]/scale)**2, 0.0))
    return patch_elements(slave[0], slave[2], nodes, pressure > 1e-9, pressure, pressure, [slave, master][:1 + master_elastic])


def test_the_coarser_of_two_elastic_surfaces_counts():
    assert _two(0.1, 0.1)[:2] == pytest.approx((10.0, 10.0))
    assert _two(0.1, 0.5)[:2] == pytest.approx((2.0, 2.0)) and _two(0.5, 0.1)[:2] == pytest.approx((2.0, 2.0))
    assert _two(0.1, 0.5, master_elastic=False)[:2] == pytest.approx((10.0, 10.0))
    assert _two(0.1, 4.0)[0] == pytest.approx(0.25)                                          # one edge wider than the patch
    assert _two(0.1, 0.5, scale=1e-3)[:2] == pytest.approx((2.0, 2.0))
