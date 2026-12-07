# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Registered criteria of galerkin.acoustics3d that are not met, kept apart so they can be kept or removed.

Thresholds as registered (no skip, no xfail). Measured on the commit that added them:
- (b) plane-wave tube, last observed order of the nodal L2 error: P1 1.12 (Z = rho c), 1.41 (2 rho c),
  1.18 (rho c (0.5 + 0.5i)) against 2 +- 0.2; P2 2.50, 2.57, 2.47 against >= 2.7.
- (d) pollution at fixed kh, P2: error ratios 1.36, 1.62 against > 1.5 each.
Diagnosis after the result (does not replace the criteria): the tube's cross-section is one cell, so the
triangulated end faces load the four corner nodes unequally and the discrete field varies across the
section (relative variation 0.034, 0.0087, 0.0022 at N = 40, 160, 640 for P1), decaying only as h: the
registered (N, 1, 1) mesh, not the solver, limits the observed order.
"""
import pytest

from test_acoustics3d import K_TUBE, RHO_C, _tube_series, order, tube_exact, tube_solve, nodal_rel
import numpy as np


@pytest.mark.parametrize("z", [RHO_C, 2 * RHO_C, RHO_C * (0.5 + 0.5j)], ids=["rho_c", "2rho_c", "complex"])
@pytest.mark.parametrize("element_order", [1, 2])
def test_b_plane_wave_tube_order(element_order, z):
    errors, refl = _tube_series(element_order, z)
    rates = order(errors)
    r_exact = (z - RHO_C) / (z + RHO_C)
    print(f"(b) P{element_order} Z={z}: errors {errors}, orders {rates}, R_h {refl[-1]:.3e} vs {r_exact:.3e}")
    if element_order == 1:
        assert 1.8 <= rates[-1] <= 2.2, rates
    else:
        assert rates[-1] >= 2.7, rates


def test_d_pollution_at_fixed_kh_p2():
    errors = []
    for mult in (1, 2, 4):
        k = K_TUBE * mult
        x, p = tube_solve(8 * mult, 2, k, RHO_C)
        exact, _ = tube_exact(x, k, RHO_C)
        errors.append(nodal_rel(p, exact))
    ratios = np.array(errors[1:]) / np.array(errors[:-1])
    print(f"(d) P2: errors {errors}, ratios {ratios} (reported against 2 +- 0.4)")
    assert np.all(ratios > 1.5), ratios
