# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.richards, review fixes after amendment 4 (post hoc): the scale floor of the balance residuals, the
refusal of a body with no outlet that fills, and a steady outward flux the soil may not supply.

A closed column in hydrostatic equilibrium moves no water: each step's change of stored water and every tag rate are
round-off, and the residual over that round-off scale read -1.0. BALANCE_SCALE_FLOOR keeps the scale at least that
fraction of the largest stored water, so a body at rest reads its round-off. A run that moves water is unchanged.
"""
import numpy as np
import pytest

from galerkin.mesh import rectangle_mesh
from galerkin.richards import (BALANCE_SCALE_FLOOR, CLOSED_FULL_FRACTION, RichardsConvergenceError,
                               VanGenuchtenMualem, solve_richards)

DOWN = (0.0, -1.0)
CELIA = VanGenuchtenMualem(residual_water_content=0.102, saturated_water_content=0.368, van_genuchten_alpha=3.35,
                           van_genuchten_exponent=2.0, saturated_hydraulic_conductivity=9.22e-5, pore_connectivity=0.5)


def report(record_property, name, value):
    record_property(name, value)
    print(name, value)


def column(times, **conditions):
    mesh = rectangle_mesh(0.05, 1.0, 2, 20)
    h0 = 0.5 - np.asarray(mesh.nodes)[:, 1]                     # water table at 0.5 m: hydrostatic, at rest
    return solve_richards(mesh, soil=CELIA, gravity_direction=DOWN, time=np.asarray(times, dtype=float),
                          initial_pressure_head=h0, **conditions)


def test_bf1_a_closed_column_at_rest_reads_its_round_off(record_property):
    r = column([0, 60, 120, 600, 3600, 86400])
    W = np.asarray(r.stored_water_per_depth)
    m1 = float(np.max(np.abs(r.mass_balance_residual)))
    m2 = float(np.max(np.abs(r.mass_balance_step_residual)))
    report(record_property, "bf1", {"m1": m1, "m2": m2, "largest_dW": float(np.max(np.abs(np.diff(W)))),
                                    "stored": float(W[0])})
    # the defect is round-off (below 1e-12 of the water held), over a scale of at least 1e-6 of it
    assert float(np.max(np.abs(np.diff(W)))) <= 1e-12 * float(W[0])
    assert m1 <= 1e-6 and m2 <= 1e-6


def test_bf2_the_floor_does_not_act_on_a_run_that_moves_water():
    r = column(np.linspace(0, 600, 7), inward_volumetric_flux={"top": 1e-5})
    W = np.asarray(r.stored_water_per_depth)
    dW = np.abs(np.diff(W))
    assert float(dW.min()) > BALANCE_SCALE_FLOOR * float(np.max(W))    # every step's own scale is above the floor
    assert float(np.max(np.abs(r.mass_balance_residual))) <= 1e-9


def test_bf3_a_closed_column_that_fills_is_refused_as_full(record_property):
    """Review 4 (post hoc): an inflow into a body with no outlet fills it, and the refusal says so."""
    with pytest.raises(RichardsConvergenceError) as info:
        column(np.linspace(0, 60, 13), inward_volumetric_flux={"top": 1e-3})   # about 11 K_s, no outlet
    text = str(info.value)
    report(record_property, "bf3", text)
    assert "the body is full and has no outlet" in text
    share = float(text.split(" % of its water at saturation")[0].rsplit(" ", 1)[1])
    assert share >= 100.0 * CLOSED_FULL_FRACTION


def test_bf4_an_outlet_removes_the_closed_body_sentence():
    with pytest.raises(RichardsConvergenceError) as info:
        column(np.linspace(0, 60, 13), inward_volumetric_flux={"top": 1e-3}, step_halvings=0, iteration_limit=1)
    assert "no outlet" in str(info.value)
    with pytest.raises(RichardsConvergenceError) as info:
        column(np.linspace(0, 60, 13), inward_volumetric_flux={"top": 1e-3}, free_drainage=("bottom",),
               step_halvings=0, iteration_limit=1)
    assert "outlet" not in str(info.value)


DAY = 86400.0
SILT = VanGenuchtenMualem(residual_water_content=0.034, saturated_water_content=0.46, van_genuchten_alpha=1.6,
                          van_genuchten_exponent=1.37, saturated_hydraulic_conductivity=0.06 / DAY)


def steady_evaporation(rate_mm_per_day, **options):
    from galerkin.richards import solve_steady_richards
    mesh = rectangle_mesh(0.1, 1.0, 1, 10)
    return solve_steady_richards(mesh, soil=SILT, gravity_direction=DOWN, prescribed_pressure_head={"bottom": 0.0},
                                 inward_volumetric_flux={"top": -rate_mm_per_day * 1e-3 / DAY}, **options)


def test_bf5_steady_evaporation_above_the_soil_s_limit_names_the_supply(record_property):
    """Review 6 (post hoc): 3 mm/day out of a 1 m silt column over a water table is above what the soil can lift
    (the 1D ODE limit lies between 1 and 1.5 mm/day); the refusal says the soil may not supply it."""
    with pytest.raises(RichardsConvergenceError) as info:
        steady_evaporation(3.0)
    text = str(info.value)
    report(record_property, "bf5", text)
    assert "tag 'top' takes water out of the body: the soil may not be able to supply that evaporation" in text
    r = steady_evaporation(1.0)                                    # below the limit it solves
    assert float(np.min(r.pressure_head)) < 0


def test_bf6_no_supply_sentence_without_an_outward_flux():
    from galerkin.richards import solve_steady_richards
    mesh = rectangle_mesh(0.1, 1.0, 1, 10)
    with pytest.raises(RichardsConvergenceError) as info:
        solve_steady_richards(mesh, soil=SILT, gravity_direction=DOWN, prescribed_pressure_head={"bottom": 0.0},
                              inward_volumetric_flux={"top": 1e-7}, iteration_limit=1, continuation_steps=1)
    assert "supply" not in str(info.value)


def test_bf7_steady_evaporation_head_near_the_limit_against_the_1d_ode(record_property):
    """Review 6 (post hoc, reported with a stated bound): 1 mm/day out of the silt column, below the limit. The exact
    top head from the 1D ODE dz/dh = -1 / (1 + E / K(h)) (quadrature, root to 1e-12) is -5.1258 m; near the limit the
    head is very sensitive to the mesh. Bound, stated after the first run: the error falls with every refinement and
    is at most 1 % at 200 cells."""
    from scipy.integrate import quad
    from scipy.optimize import brentq
    E = 1e-3 / DAY
    K = lambda h: float(SILT.conductivity(pressure_head=np.array([h]))[0])          # noqa: E731
    height = lambda top: quad(lambda h: 1.0 / (1.0 + E / K(h)), top, 0.0, limit=400,  # noqa: E731
                              epsabs=1e-13, epsrel=1e-12)[0]
    exact = brentq(lambda top: height(top) - 1.0, -50.0, -0.01, xtol=1e-12)
    heads = {}
    for nz in (10, 50, 200):
        from galerkin.richards import solve_steady_richards
        r = solve_steady_richards(rectangle_mesh(1.0 / nz, 1.0, 1, nz), soil=SILT, gravity_direction=DOWN,
                                  prescribed_pressure_head={"bottom": 0.0},
                                  inward_volumetric_flux={"top": -E}, iteration_limit=400)
        heads[nz] = float(np.min(r.pressure_head))
    report(record_property, "bf7", {"exact": exact, **{f"nz{k}": v for k, v in heads.items()},
                                    "iterations": int(r.iterations)})
    errors = [abs(heads[nz] - exact) for nz in (10, 50, 200)]
    assert errors[0] > errors[1] > errors[2]
    assert errors[2] <= 1e-2 * abs(exact)
