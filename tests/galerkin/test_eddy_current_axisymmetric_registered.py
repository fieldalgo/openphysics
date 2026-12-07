# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The pre-registered series exactly as registered, where they miss their criteria (not for the batch).

This file keeps the registered form of two judgements that failed: X-E1 on four levels (the
mu_r = 100 cylinder at delta/a = 3 and 1: finest R errors 6.4e-3 and 5.9e-3, L errors 3.1e-3 and 2.6e-3, all > 2e-3) and X-E2 with
the first 40 mm box (doubling it moved Delta L by 1.5e-3 to 2e-2 > 1e-3; at delta/c = 3 the error was
2.2e-2 > 5e-3). The passing gates of test_eddy_current_axisymmetric_solver.py use the post-result
choices (five levels; a 160 mm box). How the piece lands with these results is the user's decision;
this commit stays outside the batch and these tests fail as measured.
"""
import numpy as np
import pytest

import eddy_current_axisymmetric_cases as cases
from test_eddy_current_axisymmetric_solver import CYL, _cylinder, _judge, _plate_fe, _plate_reference
from galerkin.eddy_current_axisymmetric import coil_impedance_matrix


@pytest.mark.slow
@pytest.mark.parametrize("mu_r, ratio", [(100.0, 3), (100.0, 1)])
def test_x_e1_on_four_levels_as_registered(mu_r, ratio):
    delta = ratio * CYL["a"]
    f = cases.frequency_for(delta, mu_r=mu_r)
    z, _ = cases.cylinder_impedance(f, mu_r=mu_r, **CYL)
    r, l = [], []
    for level in range(4):
        mesh = cases.cylinder_mesh(delta, level)
        result = coil_impedance_matrix(mesh, frequency=f, **_cylinder(mesh, mu_r))
        r.append(result.resistance[0, 0, 0])
        l.append(result.inductance[0, 0, 0])
    _judge(np.array(r), z.real)
    _judge(np.array(l), z.imag / (2 * np.pi * f))


@pytest.mark.slow
@pytest.mark.parametrize("ratio, thickness", [(3, 1e-3), (1, 1e-3), (0.3, 1e-3), (3, None), (1, None), (0.3, None)])
def test_x_e2_with_the_first_40_mm_box(ratio, thickness):
    f, z = _plate_reference(ratio, thickness)
    l_ref = z.imag / (2 * np.pi * f)
    delta = ratio * 1e-3
    _r, l = _plate_fe(delta, 3, thickness, f, 40e-3)
    _r2, l2 = _plate_fe(delta, 3, thickness, f, 80e-3)
    assert abs(l - l_ref) <= 5e-3 * abs(l_ref)
    assert abs(l2 - l) <= 1e-3 * abs(l)
