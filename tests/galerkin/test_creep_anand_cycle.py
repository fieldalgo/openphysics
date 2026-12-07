# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Registered criterion A3 of the Anand point: cyclic history against Radau, order 1 +- 0.05.

Kept apart from test_creep_anand.py so that it can be kept or removed on its own. It does not meet the
registered order criterion (errors 1.11e-3, 6.51e-4, 3.56e-4, 1.88e-4, 9.70e-5: orders 0.78, 0.87,
0.92, 0.95, rising toward 1; the finest error meets <= 1e-3). The criterion is left as registered.
"""
import numpy as np

from test_creep_anand import PERIOD, _cycle_strain, _cycle_temperature, _uniaxial_reference, order, uniaxial


def test_a3_cyclic_history_converges_first_order_to_radau():
    probe = np.array([PERIOD / 4, PERIOD / 2, 3 * PERIOD / 4, PERIOD, 1.5 * PERIOD, 2 * PERIOD])
    kinks = np.arange(0.0, 2 * PERIOD + 1, PERIOD / 4)
    ref_sigma, ref_s = _uniaxial_reference(probe, _cycle_strain, _cycle_temperature, kinks, 1e-12)
    loose_sigma, loose_s = _uniaxial_reference(probe, _cycle_strain, _cycle_temperature, kinks, 1e-11)
    scale = np.max(np.abs(ref_sigma))
    assert np.max(np.abs(loose_sigma - ref_sigma)) <= 1e-9 * scale
    assert np.max(np.abs(loose_s - ref_s)) <= 1e-9 * np.max(ref_s)
    errors = []
    for k in range(5):
        t = np.linspace(0.0, 2 * PERIOD, 400 * 2 ** k + 1)
        h = uniaxial(_cycle_strain(t), t, _cycle_temperature(t))
        idx = np.searchsorted(t, probe)
        errors.append(max(np.max(np.abs(h.stress[idx, 0] - ref_sigma)) / scale,
                          np.max(np.abs(h.resistance[idx] - ref_s)) / np.max(ref_s)))
    assert errors[-1] <= 1e-3, errors
    assert np.all(np.abs(order(errors) - 1.0) <= 0.05), (errors, order(errors))
