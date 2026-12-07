# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered P2 nonlinear magnetostatics gates that miss, asserted as registered (keep out of the batch).

- Q2 axisymmetric manufactured: last two energy orders >= 3.5 (measured 2.77, 3.92).
- Q3 light level: check_newton for N1 and N3 (the last two residuals both at about 2e-16), and N2 (the line
  search finds no decrease at iteration 10).
- Q5 planar: the tangent against central differences at h = 1e-6 within 1e-7 (measured 1.1e-7).
Do not change the numbers here; the passing parts are asserted in test_magnetostatics_p2_nonlinear.py.
"""
import numpy as np
import pytest

import test_magnetostatics_p2_nonlinear as gates
from test_magnetostatics_nonlinear_solver import LIGHT


@pytest.mark.slow
def test_q2_axisymmetric_energy_order(record_property):
    J, exact, gradient, reference, levels, held = gates._q2(True)
    kwargs = dict(relative_permeability=1.0, magnetic_material={"iron": gates.IRON},
                  prescribed_magnetic_vector_potential={t: 0.0 for t in held}, coordinate_system="axisymmetric")
    energies = []
    for n in levels:
        mesh = gates.grid(np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1),
                          lambda x, y: np.zeros_like(x, dtype=int), ["iron"])
        energies.append(gates.point(mesh, kwargs, current_density=J).result.magnetic_energy)
    errors = np.abs(np.asarray(energies) - reference)/reference
    assert np.all(gates.orders(errors)[-2:] >= 3.5), gates.orders(errors)


def test_q3_light_newton_n1_and_n3(record_property):
    gates.NEWTON_FLOOR_MISSES.clear()
    try:
        gates.test_q3_n1_slab(LIGHT, record_property)
        gates.test_q3_n3_solenoid(LIGHT, (2, 4, 8, 16), record_property)
    finally:
        gates.NEWTON_FLOOR_MISSES.update({("n1", LIGHT), ("n3", LIGHT)})


def test_q3_light_n2_coax(record_property):
    gates.test_q3_n2_coax_curved(LIGHT, record_property)


def test_q5_planar_tangent():
    gates.test_q5_tangent_against_central_differences("planar")
