# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two RANS faults found by review (2026-12-23), with the cases that showed them.

1. The stopping test measured the momentum and continuity rows against one scale although their units differ: on
   the laminar air plate in mm-tonne-s the iteration ended after 3 steps with c_f(1 m) 34 times too large and no
   warning. Each block is now measured against its own largest term.
2. An outlet held only tangentially, (None, 0.0) on x = const, leaves the normal stress natural and so fixes the
   pressure, but a mean-zero gauge was added as if the domain were enclosed: the multiplier removed mass (a laminar
   channel carried 1.0 in and -0.15 out, wall shear 0.106 for Poiseuille's 0.3).
"""
import numpy as np
import pytest
from scipy.integrate import simpson

import rans_cases as rc
from galerkin import rans as gr
from galerkin.mesh import Mesh, rectangle_mesh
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


def _channel(outlet):
    H, length, nu, mean = 1.0, 4.0, 0.05, 1.0
    mesh = rectangle_mesh(length, H, 32, 12)
    velocity = {"left": lambda x, y: np.stack([6 * mean * y * (H - y) / H ** 2, 0 * y], axis=-1)}
    if outlet is not None:
        velocity["right"] = outlet
    r = solve_rans_spalart_allmaras_2d(mesh, mass_density=1.0, dynamic_viscosity=nu, wall_tags=("bottom", "top"),
                                       prescribed_velocity=velocity,
                                       prescribed_spalart_allmaras_working_variable={"left": 0.0},
                                       initial_velocity=(mean, 0.0))
    ys = np.linspace(0.0, H, 201)
    flux = [float(simpson(r.evaluate(np.column_stack([np.full_like(ys, x), ys]))["velocity"][:, 0], x=ys))
            for x in (0.0, length / 2, length * (1 - 1e-12))]
    shear = float(np.interp(length / 2, r.wall_points["bottom"][:, 0], r.wall_shear_stress["bottom"]))
    return mesh, flux, shear, 6 * nu * mean / H


@pytest.mark.parametrize("outlet", [pytest.param((None, 0.0), id="tangential-only"),
                                    pytest.param(None, id="natural")])
def test_channel_outlet_keeps_the_mass_and_poiseuille_shear(outlet, record_property):
    mesh, flux, shear, poiseuille = _channel(outlet)
    record_property("flux", flux)
    record_property("shear", shear)
    assert flux == pytest.approx([1.0, 1.0, 1.0], rel=1e-6)     # fault detection: the fault lost 115 %
    assert shear == pytest.approx(poiseuille, rel=1e-6)


def test_an_outlet_held_only_tangentially_needs_no_gauge():
    mesh = rectangle_mesh(4.0, 1.0, 8, 4)

    def parabola(x, y):
        return np.stack([6 * y * (1 - y), 0 * y], axis=-1)

    def problem(right):
        return gr._Problem(mesh, 1.0, 0.05, {"left": parabola, "right": right}, {"left": 0.0}, ("bottom", "top"),
                           None, None, None)
    assert problem(parabola).gauge          # enclosed: velocity held on every edge
    assert not problem((None, 0.0)).gauge   # the free u on x = 4 is the normal component: it fixes the pressure
    assert problem((0.0, None)).gauge       # the free v on x = 4 is tangential: it does not
