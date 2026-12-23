# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Butler-Volmer kinetics at small overpotentials.

For eta << R T / F the law is linear, i_n = i_0 (alpha_a + alpha_c) F eta / (R T). The two exponentials used to be
subtracted from each other, which keeps few digits of a small eta and none below about 1e-17 V. With both transfer
coefficients 0.5, solves at 1e-8 V and from 1e-12 to 1e-16 V were refused and 1e-20 V gave a zero potential
without an error; five of the seven voltages here failed.
"""
from decimal import Decimal, localcontext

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


FACTORS = [(1.0, 1.0), (1.0, 0.0), (0.0, 1.0), (1e-12, 1.0), (1.0, 1e-12), (0.3, 2.0)]


def _exact(forward, a, backward, b):
    with localcontext() as context:
        context.prec = 60
        return float(Decimal(forward) * Decimal(a).exp() - Decimal(backward) * Decimal(b).exp())


@pytest.mark.parametrize("forward, backward", FACTORS)
def test_the_rate_difference_against_60_digits(forward, backward):
    """At every size of the exponents, with one reactant absent too (independent review, EC-1): the error is at the
    rounding of the two rates, and of the overpotential where the rates cancel."""
    for eta in (1e-20, 1e-12, 1e-6, 1e-2, 0.5, 1.0, 1.5, 10.0, 80.0):
        for a, b in ((0.7 * eta, -0.3 * eta), (-0.7 * eta, 0.3 * eta)):
            value = float(ec._rate_difference(np.float64(forward), a, np.float64(backward), b))
            exact = _exact(forward, a, backward, b)
            if forward == backward or 0.0 in (forward, backward):
                assert abs(value - exact) <= 1e-13 * abs(exact), (a, b)
            else:
                assert abs(value - exact) <= 1e-15 * (forward * np.exp(a) + backward * np.exp(b)), (a, b)


@pytest.mark.parametrize("forward, backward", FACTORS)
@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_the_two_forms_meet(forward, backward, sign):
    """Where the larger exponent passes 1 the value is continuous and its slope is the analytic one."""
    def rate(x):
        return ec._rate_difference(np.float64(forward), 0.7 * x, np.float64(backward), -0.3 * x)

    x = sign / 0.7
    size = forward * np.exp(0.7 * x) + backward * np.exp(-0.3 * x)
    inside, outside = np.nextafter(x, 0.0), np.nextafter(np.nextafter(x, 2 * x), 2 * x)
    assert abs(rate(outside) - rate(inside)) <= 1e-14 * size
    slope = 0.7 * forward * np.exp(0.7 * x) + 0.3 * backward * np.exp(-0.3 * x)
    step = 1e-5
    assert abs((rate(x + step) - rate(x - step)) / (2 * step) - slope) <= 1e-9 * size
