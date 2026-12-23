# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The cooler example against the closed form of its three layers in series."""
import pytest

from thermoelectric3d_cases import series
from thermoelectric_cooler_3d import COLD, HOT, K, LEG, PLATE, SEEBECK, SIDE, SIGMA, cooler_mesh, solve_cooler


def test_the_example_cooling_rate_and_voltage():
    plate = (PLATE, 6e7, 375., 0.)
    _, cooling, _, voltage = series([plate, (LEG, SIGMA, K, SEEBECK), plate], COLD, HOT, .3, area=SIDE**2)
    result = solve_cooler(cooler_mesh(), .3)
    assert result.reaction_heat_rate_on("cold") == pytest.approx(cooling, rel=1e-3)
    assert result.terminal_electric_potential["cold"] == pytest.approx(voltage, rel=1e-3)
