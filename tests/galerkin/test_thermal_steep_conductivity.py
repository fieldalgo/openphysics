# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The second try of the steady heat solves with a conductivity that changes steeply with the temperature."""
import numpy as np
import pytest

from galerkin import _heat_newton as heat_newton
from galerkin._conductivity_law import ConductivityLaw
from galerkin.mesh import rectangle_mesh
from galerkin.thermal import HeatNewtonError, ThermalConductivityModel, solve_steady_heat

LENGTH, COLD, HOT = 0.01, 300.0, 400.0


def table(temperatures, conductivities):
    return ThermalConductivityModel(lambda t: np.interp(t, temperatures, conductivities),
                                    (temperatures[0], temperatures[-1]))


#: 100 W/(m K) below 330 K, 1 W/(m K) above 360 K
STEEP = table([250.0, 330.0, 360.0, 450.0], [100.0, 100.0, 1.0, 1.0])
MILD = table([250.0, 450.0], [10.0, 20.0])


def slab(model, n, cold=COLD, hot=HOT):
    mesh = rectangle_mesh(LENGTH, LENGTH/5, n, max(n//5, 1))
    x = mesh.nodes[:, 0]
    fixed = {int(i): hot if x[i] < LENGTH/2 else cold for i in np.flatnonzero((x == 0) | (x == LENGTH))}
    return solve_steady_heat(mesh, thermal_conductivity=model, prescribed_temperature=fixed)


def heat_rate(result):
    given = np.asarray(result.reaction_heat_rate_per_depth)
    return float(given[given > 0].sum())


def kirchhoff(model, cold=COLD, hot=HOT):
    t = np.linspace(cold, hot, 100001)
    k = model.evaluate(t)
    return float(np.sum(0.5*(k[1:]+k[:-1])*np.diff(t)))/LENGTH*LENGTH/5


def test_a_solve_the_first_try_finishes_never_reaches_the_second(monkeypatch):
    monkeypatch.setattr(heat_newton, "_second_try", lambda *a: pytest.fail("the second try ran"))
    assert heat_rate(slab(MILD, 20)) == pytest.approx(kirchhoff(MILD), rel=1e-3)


@pytest.mark.parametrize("n", [20, 40])
def test_a_steep_law_solves_between_the_given_temperatures(monkeypatch, n):
    with monkeypatch.context() as m:
        m.setattr(heat_newton, "_second_try", lambda *a: None)
        with pytest.raises(HeatNewtonError):
            slab(STEEP, n)
    result = slab(STEEP, n)
    assert result.temperature.min() >= COLD-1e-9 and result.temperature.max() <= HOT+1e-9


def test_the_heat_rate_reaches_the_kirchhoff_integral_with_smaller_elements():
    law = table([250.0, 320.0, 380.0, 450.0], [30.0, 30.0, 1.0, 1.0])
    off = [abs(heat_rate(slab(law, n))/kirchhoff(law)-1) for n in (20, 40, 80)]
    assert off[2] < 0.01 and off[2] < off[0]


def test_a_solution_beyond_the_range_keeps_the_range_message():
    short = table([250.0, 350.0], [10.0, 1.0])
    mesh = rectangle_mesh(LENGTH, LENGTH/5, 20, 4)
    x = mesh.nodes[:, 0]
    fixed = {int(i): 300.0 for i in np.flatnonzero((x == 0) | (x == LENGTH))}
    with pytest.raises(HeatNewtonError, match="outside a thermal conductivity model's range"):
        solve_steady_heat(mesh, thermal_conductivity=short, prescribed_temperature=fixed, heat_source_density=2e7)


def test_the_softened_slope_is_the_derivative_of_the_softened_conductivity():
    mesh = rectangle_mesh(1.0, 1.0, 3, 3)
    law = ConductivityLaw(mesh, MILD)
    t = np.linspace(300.0, 400.0, len(mesh.nodes))
    with law.softened(0.4):
        step = 1e-3
        by_difference = (law.values(t+step)-law.values(t-step))/(2*step)
        assert law.slopes(t) == pytest.approx(by_difference, rel=1e-6)
    assert np.array_equal(law.values(t), ConductivityLaw(mesh, MILD).values(t))
