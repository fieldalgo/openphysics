# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin._rounding_floor.rounding_stop and galerkin.buoyant_flow: a rounding stop needs the lowest own-scale
residual to have stopped improving over STALL_WINDOW iterations, not one iteration that did not halve it.

With SUPG the lagged tau makes Newton linear near rounding (falling by 0.5 to 0.8 per iteration, unevenly), and an
independent check found water heated through a wall flux at 300 K accepted far off the same case at 0 K, the
warning stating a much smaller error."""
import re

import numpy as np
import pytest

import buoyant_flow_cases as cases
from galerkin._rounding_floor import STALL_WINDOW, STOP_CONVERGED, STOP_ROUNDING, rounding_stop
from galerkin.buoyant_flow import BuoyantFlowConvergenceError, solve_buoyant_flow

TOLERANCE = 1e-10


# ---------------------------------------------------------------------------------- the rule on histories

def test_one_iteration_that_did_not_halve_the_residual_is_no_stall():
    # the measured own residuals of water, flux, Ra 2e5, 1e-10 K, 16 x 16 at 300 K: 7.7e-4 then 3.9e-4 (0.51 of it)
    # stopped there, the velocity 3.4e-2 off the 0 K case; the next iteration falls to 3.1e-4
    history = [1.0, 1.6e-2, 1.3e-2, 8.1e-3, 3.0e-3, 1.8e-3, 2.0e-3, 7.7e-4, 3.9e-4]
    assert rounding_stop(history, TOLERANCE, True, window=STALL_WINDOW) is None


def test_a_residual_that_rises_for_an_iteration_and_falls_again_is_no_stall():
    # the 3D engine's uneven fall near rounding: 2.7e-4, 4.2e-4, 1.7e-4, 1.3e-4
    history = [1.0, 1e-2, 1e-3, 5.0e-4, 2.7e-4, 4.2e-4]
    assert rounding_stop(history, TOLERANCE, True, window=STALL_WINDOW) is None
    assert rounding_stop(history + [1.7e-4], TOLERANCE, True, window=STALL_WINDOW) is None


def test_a_plateau_is_a_stall_after_the_window():
    falling = [1.0, 1e-2, 1e-3, 3.1e-4]
    history = falling + [3.1e-4] * STALL_WINDOW
    assert rounding_stop(history[:-1], TOLERANCE, True, window=STALL_WINDOW) is None
    assert rounding_stop(history, TOLERANCE, True, window=STALL_WINDOW) == STOP_ROUNDING
    assert rounding_stop(history, TOLERANCE, False, window=STALL_WINDOW) is None   # not at the rounding of its terms


def test_the_tolerance_in_the_own_scale_still_stops_at_once():
    assert rounding_stop([5e-11], TOLERANCE, False, window=STALL_WINDOW) == STOP_CONVERGED
    assert rounding_stop([1.0, 1e-3, 9e-11], TOLERANCE, False, window=STALL_WINDOW) == STOP_CONVERGED


def test_a_residual_still_making_new_lows_is_no_stall_when_the_iterations_are_used_up():
    # the engine asks the same question of its last state (no ``last``): a state still falling is unconverged
    history = [1.0, 1e-3, 6e-4, 3.5e-4, 2.1e-4, 1.2e-4]
    assert rounding_stop(history, TOLERANCE, True, window=STALL_WINDOW) is None


def test_without_a_window_the_test_of_one_iteration_is_kept():
    # galerkin.transient_buoyant_flow asks with no window: its time steps take a few solves, and a window of 3 made
    # five of its tests take more solves or refuse a step; it keeps the own residual above half the previous one
    history = [1.0, 1e-3, 6e-4]
    assert rounding_stop(history, TOLERANCE, True) == STOP_ROUNDING
    assert rounding_stop(history, TOLERANCE, True, window=STALL_WINDOW) is None
    assert rounding_stop([1.0, 1e-3, 4e-4], TOLERANCE, True) is None


# ---------------------------------------------------------------------------------- the engine

# textbook water near 300 K (Incropera, Table A.6): rho, mu, k, rho_c, beta
WATER = (997.0, 8.55e-4, 0.613, 4.17e6, 2.76e-4)


def _water_flux_square(rayleigh, difference, level, n=16):
    """A 20 mm square of water (n x n), the right wall at ``level`` K and the left one taking in the flux
    k difference / L, gravity scaled to ``rayleigh`` on that difference."""
    rho, mu, k, rho_c, beta = WATER
    g = rayleigh * (mu / rho) * (k / rho_c) / (beta * difference * 0.02 ** 3)
    return solve_buoyant_flow(cases.square(n, width=0.02, height=0.02), fluid_regions=("fluid",),
                              mass_density=rho, dynamic_viscosity=mu, isobaric_expansion_coefficient=beta,
                              thermal_conductivity=k, volumetric_heat_capacity=rho_c, reference_temperature=level,
                              gravitational_acceleration=(0.0, -g),
                              prescribed_velocity={t: (0.0, 0.0) for t in ("left", "right", "top", "bottom")},
                              prescribed_temperature={"right": level}, inward_heat_flux={"left": k * difference / 0.02})


def _stated(result):
    """The velocity error the rounding warning states."""
    text = [w for w in result.warnings if w.startswith("rounding limits the resolution")]
    assert len(text) == 1, result.warnings
    return float(re.search(r"wrong by at least about (?:eps T0 / dT = )?([0-9.]+e[+-]\d+)", text[0]).group(1))


@pytest.mark.parametrize("rayleigh, difference, before", [(2e5, 1e-10, 3.4e-2), (1.5e5, 2e-10, 5.0e-3)])
def test_a_linear_newton_at_rounding_is_not_stopped_while_falling(rayleigh, difference, before):
    # registered gate: the velocity at 300 K is at most 3 times the error the warning states off the same case at
    # 0 K, or the solve is refused. Before, Newton stopped after one iteration that fell by less than half, ``before``
    # off against a stated 1.7e-3 (20 times) and 8.0e-4 (6.3 times)
    quiet = _water_flux_square(rayleigh, difference, 0.0)
    try:
        loud = _water_flux_square(rayleigh, difference, 300.0)
    except BuoyantFlowConvergenceError:
        return
    error = np.abs(loud.velocity - quiet.velocity).max() / np.abs(quiet.velocity).max()
    stated = _stated(loud)
    print(f"stop: water, flux, Ra {rayleigh:g}, {difference:g} K, 16 x 16: off by {error:.2e}, stated {stated:.2e} "
          f"(was {before:.1e}), {loud.continuation[-1][1]} iterations")
    assert loud.stopped_at_rounding and error <= 3 * stated


def test_the_property_law_path_has_the_same_stop():
    # the same water case on the property-law path (a Sutherland viscosity of 8.55e-4 Pa s at 300 K, nearly constant
    # over 1e-10 K): before, 3.4e-2 off the constant-property case at 0 K after 8 iterations against a stated 1.7e-3;
    # now 4.9e-4 (registered gate as above: at most 3 times the stated number, or refused)
    from galerkin.property_laws import SutherlandLaw
    rho, mu, k, rho_c, beta = WATER
    rayleigh, difference = 2e5, 1e-10
    g = rayleigh * (mu / rho) * (k / rho_c) / (beta * difference * 0.02 ** 3)
    law = SutherlandLaw(reference_value=mu, reference_temperature=300.0, sutherland_temperature=110.0,
                        temperature_range=(250.0, 350.0))
    quiet = _water_flux_square(rayleigh, difference, 0.0)
    try:
        loud = solve_buoyant_flow(cases.square(16, width=0.02, height=0.02), fluid_regions=("fluid",),
                                  mass_density=rho, dynamic_viscosity=law, isobaric_expansion_coefficient=beta,
                                  thermal_conductivity=k, volumetric_heat_capacity=rho_c, reference_temperature=300.0,
                                  gravitational_acceleration=(0.0, -g),
                                  prescribed_velocity={t: (0.0, 0.0) for t in ("left", "right", "top", "bottom")},
                                  prescribed_temperature={"right": 300.0},
                                  inward_heat_flux={"left": k * difference / 0.02})
    except BuoyantFlowConvergenceError:
        return
    error = np.abs(loud.velocity - quiet.velocity).max() / np.abs(quiet.velocity).max()
    stated = _stated(loud)
    print(f"stop: the law path, water, flux, Ra 2e5, 1e-10 K: off by {error:.2e}, stated {stated:.2e}")
    assert loud.dynamic_viscosity["fluid"][0] < loud.dynamic_viscosity["fluid"][1]                # the law path
    assert loud.stopped_at_rounding and error <= 3 * stated
