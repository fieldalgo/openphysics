# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""G1 and G2 of the non-Newtonian flow registration: the Newtonian limit.

G1: a Newtonian law (one, or a region table of them) through solve_non_newtonian_flow equals galerkin.stokes
(rho = 0) and galerkin.navier_stokes (rho > 0, the lid-driven cavity at Re 100) bit for bit: velocity and pressure
byte-identical, flow rates and wall shear equal. It can be exact because the Newtonian path calls those solvers
unchanged.

G2: the quadrature-point assembly fed a constant law (a Carreau with mu_0 = mu_inf, so mu' = 0) agrees with
galerkin.stokes to max |du| / max |u| <= 1e-12 and the same for the pressure: the rounding difference of the
viscosity inside rather than outside the quadrature sum.
"""
import numpy as np
import pytest

import stokes_cases as cases
import galerkin.non_newtonian as nn
from galerkin.navier_stokes import solve_navier_stokes
from galerkin.stokes import solve_stokes


def _lid(x, y):
    return np.stack([np.where((x > 0) & (x < 1), 1.0, 0.0), 0 * x], axis=-1)


CAVITY = {"top": _lid, "bottom": (0.0, 0.0), "left": (0.0, 0.0), "right": (0.0, 0.0)}


def _channel():
    mesh = cases.box_mesh(2.0, 1.0, 8, 6, layers=0.5)
    velocity, _pressure = cases.poiseuille(3.0, 1.0, 1.0)
    return mesh, {"left": velocity, "bottom": (0.0, 0.0), "top": (0.0, 0.0)}, {"right": (0.0, 0.0)}


def _same(a, b):
    assert np.array_equal(a.velocity, b.velocity) and np.array_equal(a.pressure, b.pressure)
    assert a.volumetric_flow_rate_per_depth == b.volumetric_flow_rate_per_depth
    assert a.wall_shear_stress.keys() == b.wall_shear_stress.keys()
    for tag in a.wall_shear_stress:
        assert np.array_equal(a.wall_shear_stress[tag], b.wall_shear_stress[tag])
    assert a.viscous_dissipation_per_depth == b.viscous_dissipation_per_depth


@pytest.mark.parametrize("table", [False, True], ids=["one law", "region table"])
def test_g1_stokes_bit_for_bit(table):
    mesh, prescribed, traction = _channel()
    mu = {"lower": 1.0, "upper": 2.5} if table else 1.0
    model = {k: nn.Newtonian(dynamic_viscosity=v) for k, v in mu.items()} if table else nn.Newtonian(dynamic_viscosity=1.0)
    ref = solve_stokes(mesh, dynamic_viscosity=mu, prescribed_velocity=prescribed, traction=traction)
    got = nn.solve_non_newtonian_flow(mesh, viscosity_model=model, mass_density=0.0, prescribed_velocity=prescribed,
                                      traction=traction)
    _same(ref, got)
    assert got.newton_residuals == () and got.continuation == () and got.yielded is None


def test_g1_navier_stokes_cavity_bit_for_bit():
    mesh = cases.box_mesh(1.0, 1.0, 16, 16)
    ref = solve_navier_stokes(mesh, mass_density=100.0, dynamic_viscosity=1.0, prescribed_velocity=CAVITY)
    got = nn.solve_non_newtonian_flow(mesh, viscosity_model=nn.Newtonian(dynamic_viscosity=1.0), mass_density=100.0,
                                      prescribed_velocity=CAVITY)
    _same(ref, got)
    assert got.newton_residuals == ref.newton_residuals


@pytest.mark.parametrize("case", ["channel", "cavity"])
def test_g2_constant_law_through_the_quadrature_points(case, record_property):
    if case == "channel":
        mesh, prescribed, traction = _channel()
    else:
        mesh, prescribed, traction = cases.box_mesh(1.0, 1.0, 16, 16), CAVITY, None
    law = nn.Carreau(zero_shear_viscosity=1.7, infinite_shear_viscosity=1.7, time_constant=1.0, flow_behavior_index=0.5)
    ref = solve_stokes(mesh, dynamic_viscosity=1.7, prescribed_velocity=prescribed, traction=traction)
    got = nn.solve_non_newtonian_flow(mesh, viscosity_model=law, mass_density=0.0, prescribed_velocity=prescribed,
                                      traction=traction)
    du = float(np.max(np.abs(got.velocity - ref.velocity)) / np.max(np.abs(ref.velocity)))
    dp = float(np.max(np.abs(got.pressure - ref.pressure)) / np.max(np.abs(ref.pressure)))
    record_property("velocity_difference", du)
    record_property("pressure_difference", dp)
    print(case, du, dp)
    assert du <= 1e-12 and dp <= 1e-12
    assert np.allclose(got.dynamic_viscosity, 1.7, rtol=1e-15, atol=0.0)
