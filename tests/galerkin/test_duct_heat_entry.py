# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.duct_heat.solve_duct_heat_entry against registered gates E1 to E10.

Lab study openphysics-duct-heat-entry. The stored values are its modal reference's (own error at most 1.2e-4), at
z* = z/(D Pe). E9, which compares with a solve that has the conduction along the duct, takes minutes and was run there.
"""
import functools
import warnings

import numpy as np
import pytest
from test_duct_heat import (BETWEEN, COLD, ONE, UNIT, WALLS, lines, plates, quiet, square, tensor,
                            with_heater)

from galerkin.duct_heat import AxialConductionWarning, solve_duct_heat, solve_duct_heat_entry
from galerkin.mhd_duct import rectangular_duct_mesh, solve_mhd_duct

STARS = (1e-3, 1e-2, 1e-1)


def decades(last, first=-4, each=6):
    """z* from 10**first to ``last``, ``each`` a decade."""
    return np.unique(np.append(10.0**np.arange(first, np.log10(last)-1e-9, 1/each), last))


def march(flow, positions, inlet=0.0, **arguments):
    return quiet(solve_duct_heat_entry, flow, positions=positions, inlet_temperature=inlet, **arguments)


@functools.lru_cache
def between(ha):
    if ha:
        return plates(ha)
    return quiet(solve_mhd_duct, tensor(np.linspace(-0.5, 0.5, 3), lines(1/40)), magnetic_flux_density=(0.0, 0.0),
                 **BETWEEN, **UNIT)


@pytest.mark.parametrize("ha, values", [(0.0, (15.4270554, 8.8031490, 8.2352938)),
                                        (20.0, (24.5152078, 12.2503127, 10.9844697)),
                                        (100.0, (29.5051293, 13.3748087, 11.7681746))])
def test_e1_a_uniform_flux_between_plates(ha, values):
    places = decades(0.1)
    result = march(between(ha), 16*places, inward_heat_flux={"top": 1.0, "bottom": 1.0}, **COLD)
    for star, value, limit in zip(STARS, values, (1e-2, 5e-3, 2e-3), strict=True):
        assert result.nusselt_number[np.argmin(abs(places-star))] == pytest.approx(value, rel=limit)
    assert result.bulk_temperature == pytest.approx(16*places, rel=1e-10)                # 2 q z/(rho_c Q)
    assert result.peclet_number == pytest.approx(4.0, rel=1e-3)


@pytest.mark.parametrize("ha, values", [(0.0, (12.8217261, 7.7404962, 7.5407009)),
                                        (20.0, (18.8314469, 9.7628611, 9.3873944)),
                                        (100.0, (20.5866393, 10.1493569, 9.7710047))])
def test_e2_walls_of_constant_temperature(ha, values):
    places = decades(0.1)
    result = march(between(ha), 16*places, prescribed_temperature={"top": 1.0, "bottom": 1.0}, **COLD)
    for star, value, limit in zip(STARS, values, (1e-2, 5e-3, 2e-3), strict=True):
        k = np.argmin(abs(places-star))
        assert result.nusselt_number[k] == pytest.approx(value, rel=limit)
        assert result.wall_nusselt_number["top"][k] == pytest.approx(value, rel=limit)
    assert np.all(result.wall_temperature["top"] == 1.0) and result.developed_length is None


def test_e3_far_downstream_it_is_the_developed_solution():
    heat = dict(inward_heat_flux={"right": 1.0}, axially_uniform_heat={"top": 0.5}, **ONE)
    flow = square(20.0, 0.1)
    developed = solve_duct_heat(flow, **heat)
    result = march(flow, 4*np.append(decades(1.0, -2, 4), 1.001), **heat)
    rise = result.temperature[-1]-result.bulk_temperature[-1]
    assert np.abs(rise-developed.temperature_rise).max() <= 1e-6*np.abs(developed.temperature_rise).max()
    slope = np.diff(result.bulk_temperature[-2:])/np.diff(result.positions[-2:])
    assert slope == pytest.approx(developed.axial_temperature_gradient, rel=1e-8)
    target = 0.95*np.mean([developed.wall_temperature_rise[tag] for tag in WALLS])
    above = np.mean([result.wall_temperature[tag] for tag in WALLS], axis=0)-result.bulk_temperature
    assert result.developed_length == result.positions[np.flatnonzero(above >= target)[0]]


def test_e4_order_two_along_the_duct():
    def run(steps):
        return march(plates(20.0), [0.4, 0.8, 1.2, 1.6], inward_heat_flux={"top": lambda z: 1+np.sin(3*z)},
                     heat_source_density=lambda p, z: np.cos(2*z)*(1+p[:, 1]), steps_per_interval=steps,
                     **COLD).temperature[-1]
    fine = run(96)
    coarse, middle = (np.abs(run(steps)-fine).max() for steps in (4, 8))
    assert np.log2(coarse/middle) >= 1.9


@pytest.mark.parametrize("ha, values", [(20.0, (7.3221020, 0.3235056, 3.5633516, 0.7797536)),
                                        (100.0, (11.1483899, 0.2419828, 4.4604489, 0.6815030))])
def test_e5_a_square_duct_heated_on_one_side(ha, values):
    places = decades(0.1, -3, 3)
    result = march(square(ha, 0.1), 4*places, inward_heat_flux={"right": 1.0}, **COLD)
    found = [number for star in (1e-2, 1e-1) for k in [np.argmin(abs(places-star))]
             for number in (result.wall_nusselt_number["right"][k], result.maximum_wall_temperature[k])]
    assert found == pytest.approx(values, rel=1e-2)


def test_e6_heat_on_a_part_of_an_oblique_duct():
    """The positions name both ends of the heated part; the callback is never asked at them."""
    angle, line, scale = np.pi/6, lines(1/60), (8/3)**2
    flow = quiet(solve_mhd_duct, tensor(2*line, line), magnetic_flux_density=(30*np.sin(angle), 30*np.cos(angle)),
                 volumetric_flow_rate=8.0, **UNIT)
    behind = decades(0.15)[6:]
    places = np.unique(np.round(np.concatenate([
        decades(0.03), [0.04, 0.05], 0.05+behind[behind < 0.1], [0.08, 0.15], 0.15+behind[behind < 0.14],
        [0.16, 0.3]]), 12))
    asked = []

    def flux(z):
        asked.append(z)
        return 1.0 if 0.05*scale < z < 0.15*scale else 0.0
    result = march(flow, scale*places, inward_heat_flux={"top": flux},
                   heat_source_density=lambda p, z: np.exp(-(1-p[:, 1])/0.5), **COLD)
    values = (0.1978199, 1.0607706, 1.5960107, 1.1744281, 1.0934724)
    for star, value in zip((0.03, 0.08, 0.15, 0.16, 0.3), values, strict=True):
        assert result.maximum_wall_temperature[np.argmin(abs(places-star))] == pytest.approx(value, rel=1e-2)
    assert not set(asked) & set((scale*places).tolist()) and result.developed_length is None


def test_e7_the_heat_balance():
    flow, places = square(0.0), 4*decades(0.3, -3, 3)
    result = march(flow, places, 1.0, inward_heat_flux={"right": lambda z: 1+z}, axially_uniform_heat={"top": 0.5},
                   heat_source_density=lambda p, z: z*np.ones(len(p)), **ONE)
    assert result.relative_energy_balance <= 1e-10
    result = march(flow, places, 1.0, prescribed_temperature={"left": 2.0, "right": lambda z: 1+z},
                   inward_heat_flux={"top": 1.0}, **ONE)
    assert result.relative_energy_balance <= 1e-10


def test_e8_solid_walls():
    y = np.concatenate([[-1.2, -1.1], lines(1/40), [1.1, 1.2]])
    mesh = tensor(np.linspace(-0.5, 0.5, 3), y, region=lambda cx, cy: abs(cy) > 1)
    flow = quiet(solve_mhd_duct, mesh, dynamic_viscosity={"liquid": 1.0},
                 electrical_conductivity={"liquid": 1.0, "wall": 0.5}, magnetic_flux_density=(0.0, 20.0),
                 solid_regions=("wall",), **BETWEEN)
    heat = dict(thermal_conductivity={"liquid": 1.0, "wall": 3.0}, volumetric_heat_capacity={"liquid": 1.0},
                inward_heat_flux={"top": 1000.0})
    developed = solve_duct_heat(flow, **heat).temperature_rise
    result = march(flow, 16*decades(2.0), **heat)
    rise = result.temperature[-1]-result.bulk_temperature[-1]
    assert np.abs(rise-developed).max() <= 1e-6*np.abs(developed).max()


def test_positions_count_downstream_whatever_the_sign_of_the_flow():
    forward = quiet(solve_mhd_duct, square(0.0).mesh, magnetic_flux_density=(0.0, 3.0), volumetric_flow_rate=4.0,
                    **UNIT)
    back = quiet(solve_mhd_duct, square(0.0).mesh, magnetic_flux_density=(0.0, 3.0), volumetric_flow_rate=-4.0, **UNIT)
    one, other = (march(flow, [0.0, 0.5, 1.0], 300.0, inward_heat_flux={"top": 1.0}, **COLD)
                  for flow in (forward, back))
    np.testing.assert_allclose(other.temperature, one.temperature, rtol=1e-12)
    assert np.all(one.temperature[0] == 300.0) and np.isnan(one.nusselt_number[0])


def test_the_entry_shares_what_the_review_of_the_developed_solver_found():
    """Shared edges, walls beside liquid and solid, the field at the solve and the flow's own array, far downstream."""
    given = np.array([0.0, 3.0])
    flow = quiet(solve_mhd_duct, with_heater(True), magnetic_flux_density=given, volumetric_flow_rate=4.0, **UNIT)
    given[:] = 0.0, 40.0
    heat, places = dict(inward_heat_flux={"top": 1.0}, **ONE), 4*decades(1.0, -2, 4)
    developed, result = solve_duct_heat(flow, **heat), march(flow, places, **heat)
    assert result.bulk_temperature[-1] == pytest.approx(developed.axial_temperature_gradient*places[-1], rel=1e-10)
    for name, rise in developed.wall_temperature_rise.items():
        assert result.wall_temperature[name][-1]-result.bulk_temperature[-1] == pytest.approx(rise, rel=1e-5)
    array = march(flow, places, inward_heat_flux={"top": 1.0}, heat_source_density=flow.heat_source_density(), **COLD)
    np.testing.assert_allclose(array.temperature, result.temperature, rtol=1e-10)
    with pytest.raises(ValueError, match="share an edge"):
        march(flow, places, inward_heat_flux={"top": 1.0}, prescribed_temperature={"heater": 1.0}, **ONE)
    cancel = march(flow, places, inward_heat_flux={"left": 1.0, "right": -1.0}, **COLD)
    assert np.all(np.isnan(cancel.nusselt_number)) and np.all(cancel.wall_nusselt_number["left"] > 0)


# -- E10: refusals and the warning --------------------------------------------------------------------------------

def test_e10_a_flow_that_runs_back_is_refused():
    """Between perfectly conducting walls across the field the liquid runs back beside the side jets."""
    flow = quiet(solve_mhd_duct, rectangular_duct_mesh(width=2.0, height=2.0, hartmann_number=100.0, field_axis="y"),
                 magnetic_flux_density=(0.0, 100.0), pressure_gradient=1.0, floating_electrodes=(("top",), ("bottom",)),
                 **UNIT)
    with pytest.raises(ValueError, match="runs backward"):
        march(flow, [1.0], inward_heat_flux={"top": 1.0}, **ONE)


@pytest.mark.parametrize("change, message", [
    (dict(positions=[1.0, 0.5]), "increasing"), (dict(positions=[-1.0, 0.5]), "increasing"),
    (dict(positions=[0.0]), "behind the inlet"), (dict(positions=[]), "increasing"),
    (dict(steps_per_interval=0), "steps_per_interval"), (dict(inlet_temperature=np.nan), "inlet_temperature"),
    (dict(inward_heat_flux={"top": 1.0}, prescribed_temperature={"top": 1.0}), "two thermal conditions"),
    (dict(axially_uniform_heat={"top": 1.0}, prescribed_temperature={"left": 1.0}), "touches a wall"),
    (dict(inward_heat_flux={"top": lambda z: np.inf}), "the callback's value"),
    (dict(prescribed_temperature={"lid": 1.0}), "unknown boundary edge tag")])
def test_e10_bad_input_is_refused(change, message):
    given = dict(positions=[1.0], inlet_temperature=0.0, **ONE)
    with pytest.raises(ValueError, match=message):
        quiet(solve_duct_heat_entry, square(20.0), **{**given, **change})


def test_e10_the_warning_about_conduction_along_the_duct():
    flow = plates(20.0)

    def warned(peclet, **arguments):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            solve_duct_heat_entry(flow, positions=[1.0, 2.0, 3.0], inlet_temperature=0.0, thermal_conductivity=1.0,
                                  volumetric_heat_capacity=peclet/4, joule_heating=False, viscous_heating=False,
                                  **arguments)
        return [w.message for w in caught if isinstance(w.message, AxialConductionWarning)]
    steady = dict(inward_heat_flux={"top": 1.0})
    (message,) = warned(49.0, **steady)
    assert message.peclet == pytest.approx(49.0, rel=1e-3) and message.jump is None
    assert warned(51.0, **steady) == []
    for peclet in (51.0, 1e4):
        (message,) = warned(peclet, inward_heat_flux={"top": lambda z: float(z > 2.0)})
        assert message.jump == pytest.approx(2.0, abs=0.3) and "'top' jumps" in str(message)
    assert warned(51.0, inward_heat_flux={"top": lambda z: 1+0.2*z}) == []
