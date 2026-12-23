# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Butler-Volmer kinetics at small overpotentials.

For eta << R T / F the law is linear, i_n = i_0 (alpha_a + alpha_c) F eta / (R T). The two exponentials used to be
subtracted from each other, which keeps few digits of a small eta and none below about 1e-17 V. With both transfer
coefficients 0.5, solves at 1e-8 V and from 1e-12 to 1e-16 V were refused and 1e-20 V gave a zero potential
without an error; five of the seven voltages here failed.
"""
import numpy as np
import pytest

from galerkin import electrochemistry as ec
from galerkin.mesh import rectangle_mesh

VOLTAGES = [1e-6, 1e-8, 1e-10, 1e-12, 1e-14, 1e-16, 1e-20]


def _secondary(voltage, kinetics):
    electrode = ec.ElectrodeReaction(exchange_current_density=100.0, electrode_potential=voltage, kinetics=kinetics,
                                     anodic_transfer_coefficient=0.7, cathodic_transfer_coefficient=0.3)
    result = ec.solve_secondary_current_distribution(
        rectangle_mesh(1e-2, 1e-2, 6, 6), electrical_conductivity=10.0, temperature=298.15,
        prescribed_electric_potential={"right": 0.0}, electrodes={"left": electrode})
    return np.asarray(result.electric_potential) / voltage, result.inward_current_per_depth["left"] / voltage


@pytest.mark.parametrize("voltage", VOLTAGES)
def test_a_small_voltage_gives_the_linear_law(voltage):
    potential, current = _secondary(voltage, "butler-volmer")
    linear, linear_current = _secondary(voltage, "linear")
    # the next term of the law is (alpha_a - alpha_c) F eta / (2 R T) relative: 8 per volt here
    bound = 10.0 * voltage + 1e-10
    assert np.max(np.abs(potential - linear)) <= bound * np.max(np.abs(linear))
    assert abs(current - linear_current) <= bound * abs(linear_current)
