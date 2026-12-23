# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A RANS fault found by review (2026-12-23), with the case that showed it.

The stopping test measured the momentum and continuity rows against one scale although their units differ: on the
laminar air plate in mm-tonne-s the iteration ended after 3 steps with c_f(1 m) 34 times too large and no warning.
Each block is now measured against its own largest term.
"""
import numpy as np
import pytest

import rans_cases as rc
from galerkin.mesh import Mesh
from galerkin.rans import solve_rans_spalart_allmaras_2d

pytestmark = pytest.mark.filterwarnings("ignore::galerkin.rans.RansExperimentalWarning")

NU_AIR = 1.5e-5


def _laminar_plate(L=1.0, T=1.0, M=1.0):
    """The laminar air plate (rho 1.2, nu 1.5e-5, U = 1 m/s, nt = 0 at the inflow) on M1 in the units L, T, M."""
    base = rc.plate_mesh(1)
    mesh = Mesh(base.nodes * L, base.triangles, base.boundary, base.boundary_edges)
    nu, rho, U = NU_AIR * L * L / T, 1.2 * M / L ** 3, L / T
    r = solve_rans_spalart_allmaras_2d(
        mesh, mass_density=rho, dynamic_viscosity=rho * nu, wall_tags=("plate",),
        prescribed_velocity={"inflow": (U, 0.0), "symmetry": (None, 0.0)},
        prescribed_spalart_allmaras_working_variable={"inflow": 0.0}, initial_velocity=(U, 0.0),
        characteristic_velocity=U)
    x = r.wall_points["plate"][:, 0] / L
    return r.iteration_count, float(np.interp(1.0, x, r.skin_friction_coefficient["plate"])), r.velocity / U


@pytest.fixture(scope="module")
def si_plate():
    return _laminar_plate()


@pytest.mark.parametrize("units", [pytest.param((1e3, 1.0, 1e-3), id="mm-tonne-s"),
                                   pytest.param((1e3, 1.0, 1.0), id="mm-kg-s", marks=pytest.mark.slow)])
def test_laminar_plate_is_the_same_in_other_units(si_plate, units, record_property):
    steps, cf, velocity = _laminar_plate(*units)
    steps0, cf0, velocity0 = si_plate
    record_property("steps", (steps0, steps))
    record_property("cf", (cf0, cf))
    assert 0.9 * 2.5717e-3 < cf0 < 1.1 * 2.5717e-3           # Blasius 0.664 / sqrt(Re_x) at x = 1 m
    assert steps == steps0
    assert cf == pytest.approx(cf0, rel=1e-8)
    assert np.max(np.abs(velocity - velocity0)) <= 1e-8 * np.max(np.abs(velocity0))
