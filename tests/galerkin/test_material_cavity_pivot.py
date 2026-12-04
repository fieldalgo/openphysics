# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The material cavity's returned eigenvectors keep their phase convention on a symmetric box.

``MaterialCavityResult`` promises that each mode's pivot coefficient, the lowest index among the
largest-magnitude edge coefficients (``galerkin.core.pivots.pivot_index``), is real and positive.
On the symmetric Kuhn box most modes have 4- or 8-fold exact magnitude ties among edges whose
coefficients differ in sign, so which tied entry the solver rotates decides the sign of the
returned mode. These 18 cases check the returned array itself, through the public solver; the
same solves break a plain-argmax convention in 14 to 16 of them, depending on the OpenBLAS
kernel.
"""

import itertools
import warnings

import numpy as np
import pytest

from galerkin import CavityMaterialRegion, solve_material_cavity_box
from galerkin.core.pivots import pivot_index

LENGTHS = (1.0, 0.8, 0.6)
CASES = list(itertools.product((150e6, 200e6, 260e6), (4 + 0.4j, 2.2 + 0.02j, 4.0), (1.0, 1.2 + 0.05j)))


@pytest.mark.parametrize("target,eps,mu", CASES)
def test_every_returned_mode_of_the_symmetric_box_meets_the_phase_contract(target, eps, mu):
    slab = CavityMaterialRegion(lower_corner_position=(0, 0, 0), upper_corner_position=(1.0, 0.8, 0.3),
                                relative_permittivity=eps, relative_permeability=mu)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        result = solve_material_cavity_box(box_size=LENGTHS, subdivision_count=(4, 4, 4), regions=[slab],
                                           mode_count=5, target_frequency=target)
    q = result.mass_normalized_electric_field_line_integral
    pivots = q[pivot_index(q, axis=0), np.arange(q.shape[1])]
    assert np.all(pivots.real > 0) and np.all(abs(pivots.imag) <= 1e-14 * pivots.real)
