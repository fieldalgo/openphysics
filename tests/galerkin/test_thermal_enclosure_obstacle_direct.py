# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""O3: view factors past a convex obstacle against an independent direct double integral.

Every wall pair of a 28-gon cavity whose view the eccentric 6-gon obstacle shadows or partly blocks
(276 pairs, 122 of them fully shadowed) is compared with the double integral of cos_i cos_j / (2 r)
times a visibility indicator: segment clipping against the obstacle, the indicator's transitions on j
found by bisection to 1e-15, the outer integrand's kinks by a 513-point scan and bisection, adaptive
quadrature on every smooth piece. The reference's own convergence (epsabs 1e-12 against 1e-14) is
asserted at 1e-11 and the gate is 1e-9, both fixed before the results. Its own file: it takes minutes.
"""

import numpy as np
import pytest

from galerkin import _view_factors_2d as vf2d
from test_thermal_enclosure_obstacle import Reference, _shadow_pairs, o3_case


@pytest.mark.slow
def test_o3_shadowed_pairs_against_the_direct_double_integral():
    a, b, normal, body, V = o3_case()
    F = vf2d.view_factors(a, b, normal, body, (V, 0))
    clear = vf2d.view_factors(a, b, normal, -np.ones(len(a), int), None)
    pairs = _shadow_pairs(a[:28], b[:28], normal[:28], V, clear[:28, :28])
    assert len(pairs) >= 200
    L = np.linalg.norm(b - a, axis=1)
    fine, coarse = Reference(a, b, normal, V, 1e-14), Reference(a, b, normal, V, 1e-12)
    worst, self_worst = 0.0, 0.0
    for i, j in pairs:
        ref = fine.pair(i, j) / L[i]
        self_worst = max(self_worst, abs(coarse.pair(i, j) / L[i] - ref))
        worst = max(worst, abs(F[i, j] - ref))
    assert self_worst <= 1e-11
    assert worst <= 1e-9
