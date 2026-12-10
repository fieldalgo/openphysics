# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Second registration R2 for galerkin.acoustics3d: the tube criteria (b) and (d) on cross-section-refined meshes.

R1's (b) order and (d) P2 criteria are not met; they stay on the record and are asserted as registered in a
separate commit. R2 is a new question asked after R1's results, a check of R1's diagnosis (a one-cell cross-
section): do the registered orders appear when the cross-section is refined too? Its results do not turn R1
into a pass. Registered before running: (b) meshes (N, N/10, N/10), P1 N = 20..160, P2 N = 10..80, last-pair
order P1 2 +- 0.2, P2 >= 2.7 (prediction 4); reported: the matched-end |R_h| and the cross-section variation.
(d) meshes (N, N/8, N/8), kh fixed (P1 2 pi/16, P2 element 2 pi/8), k = 2 pi (1, 2, 4): error grows with k and
each ratio > 1.5 (2 +- 0.4 reported); the first P2 ratio (N = 8, n = 1) was flagged beforehand as at risk.
"""
import numpy as np
import pytest

from galerkin.acoustics3d import solve_acoustic_pressure_3d
from galerkin.mesh3d import box_mesh
from test_acoustics3d import C, K_TUBE, RHO, RHO_C, TUBE_L, V0, nodal_rel, order, reflection, space, tube_exact

IMPEDANCES = [RHO_C, 2 * RHO_C, RHO_C * (0.5 + 0.5j)]


def solve(n_axial, n_cross, element_order, k, z):
    mesh = space(box_mesh(TUBE_L, 0.1, 0.1, n_axial, n_cross, n_cross), element_order)
    p = solve_acoustic_pressure_3d(mesh, frequency=k * C / (2 * np.pi), mass_density=RHO, speed_of_sound=C,
                                   outward_normal_velocity={"x0": -V0},
                                   specific_acoustic_impedance={"x1": z}).acoustic_pressure
    return mesh.nodes, p


def cross_variation(nodes, p):
    x = np.round(nodes[:, 0], 12)
    spread = max(float(np.ptp(p[x == v].real) + np.ptp(p[x == v].imag)) for v in np.unique(x))
    return spread / float(np.max(np.abs(p)))


def series(element_order, z):
    levels = (20, 40, 80, 160) if element_order == 1 else (10, 20, 40, 80)
    errors, refl, variation = [], [], []
    for n in levels:
        nodes, p = solve(n, n // 10, element_order, K_TUBE, z)
        exact, _ = tube_exact(nodes[:, 0], K_TUBE, z)
        errors.append(nodal_rel(p, exact))
        refl.append(abs(reflection(nodes[:, 0], p, K_TUBE)))
        variation.append(cross_variation(nodes, p))
    return errors, refl, variation


def _check_b(element_order, z):
    errors, refl, variation = series(element_order, z)
    rates = order(errors)
    print(f"R2-b P{element_order} Z={z}: errors {errors} orders {rates}; cross variation {variation} orders "
          f"{order(variation)}" + (f"; |R_h| {refl} orders {order(refl)}" if z == RHO_C else ""))
    if element_order == 1:
        assert 1.8 <= rates[-1] <= 2.2, rates
    else:
        assert rates[-1] >= 2.7, rates


@pytest.mark.slow
@pytest.mark.parametrize("z", IMPEDANCES, ids=["rho_c", "2rho_c", "complex"])
def test_r2_b_tube_order_p1(z):
    _check_b(1, z)


@pytest.mark.parametrize("z", IMPEDANCES, ids=["rho_c", "2rho_c", "complex"])
def test_r2_b_tube_order_p2(z):
    _check_b(2, z)


@pytest.mark.parametrize("element_order", [1])     # P2 does not meet it: asserted apart, as registered
def test_r2_d_pollution_at_fixed_kh(element_order):
    errors = []
    for mult in (1, 2, 4):
        k = K_TUBE * mult
        n = (16 if element_order == 1 else 8) * mult
        nodes, p = solve(n, n // 8, element_order, k, RHO_C)
        exact, _ = tube_exact(nodes[:, 0], k, RHO_C)
        errors.append(nodal_rel(p, exact))
    ratios = np.array(errors[1:]) / np.array(errors[:-1])
    print(f"R2-d P{element_order}: errors {errors}, ratios {ratios} (2 +- 0.4 reported)")
    assert np.all(ratios > 1.5), ratios
