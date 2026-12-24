# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.rans: the solution does not depend on the mass unit or on the density (checks registered 2026-12-22,
before the fix of the gradient-jump penalty's momentum weight was run as product code).

The flat plate M1 of test_rans_flat_plate (nu = 2e-7, the default start) is solved with mass_density = k rho and
dynamic_viscosity = k mu, nu, the velocities and nt unchanged, and compared with k = 1 in the max norm relative to the
k = 1 field: velocity, nt and p/k.

Registered:
- U0: the penalty's u and v rows scale exactly with rho and its nt rows do not depend on rho, so at rho = 1 the
  residual, and every solve, is what it was before the fix.
- U1 (slow): k = 1e-4 and 1e4, and k = 1e-3, 1e3, 2^-10, 2^10: velocity, nt and p/k within 1e-8.
- U4 (slow): rho = 998 (water) and 1.2 (air) with the same nu, against rho = 1: the same criterion as U1. On M2 (from
  the default start) rho = 998 gives no wall point with c_f < 0, and c_f(0.97) within 1e-6 of the rho = 1 value
  2.72039757e-3, measured on M2 before the fix (the fix leaves every rho = 1 solve bit-identical).

Registered 2026-12-22 for the step control and the linear solves taking each block in its own units (one base
unit scaled at a time on M1; coordinates x L; nu, nt x L^2/T; U x L/T; rho x M/L^3; fields mapped back by u T/L,
nt T/L^2, p L T^2/M; slow):
- U1 (amendment 1, test_u1_powers_of_two_are_bit_identical): at 2^-10 and 2^10 for each of L, T, M: velocity, nt, p
  and c_f bit-identical to the base run and the step count equal. Asserted as registered.
- U2 (test_u2_powers_of_ten_regression_pins): at 1e-3 and 1e3 for each of L, T, M: the step count equal and
  velocity, nt, p and c_f within 1e-8. Recorded (registered_met), not asserted; the misses are in
  docs/validation/registered-not-met.md. The test asserts a regression pin fixed after the measurement (post hoc),
  every field within 1e-7, which only catches a regression and is not an accuracy gate. The step count is recorded,
  not compared: it differs between CPU kernels (26 steps for the base on one, 34 on another).

The step control uses the momentum block alone, chosen after measurement (post hoc; rans.md, Unit invariance).

U1 and U4 of the penalty fix were recorded as registered and not met at the default stopping tolerance (velocity
1.6e-8, nt 7.8e-8, p/k 3.9e-9). With the step control and the linear solves in the units of each block they agree
within 3.3e-13, and bit for bit at 2^+-10. The asserted bound for them, REGRESSION = 1e-7, is a regression limit, not
the registered criterion: before the penalty fix the differences were 1e-2 to 1.
"""
import functools
import numpy as np
import pytest

import rans_cases as rc
from galerkin import rans as gr
from galerkin.rans import solve_rans_spalart_allmaras_2d

NU = 2e-7
REGISTERED = 1e-8
U2_PIN_RELATIVE = 1e-7          # U2 regression pin (post hoc), not an accuracy gate
REGRESSION = 1e-7               # a regression limit; the registered criterion is REGISTERED (not met, see above)
CF_M2_RHO1 = 2.72039757e-3      # c_f(0.97) on M2 at rho = 1 from the default start, measured before the fix


def _solve(level, density):
    kw = rc.plate_conditions(NU)
    kw["mass_density"], kw["dynamic_viscosity"] = density, density * NU
    return solve_rans_spalart_allmaras_2d(rc.plate_mesh(level), **kw)


def _relative(result, base, density):
    def rel(a, b):
        return float(np.max(np.abs(a - b)) / np.max(np.abs(b)))
    return dict(velocity=rel(result.velocity, base.velocity),
                nt=rel(result.spalart_allmaras_working_variable, base.spalart_allmaras_working_variable),
                pressure=rel(result.pressure / density, base.pressure))


def _scaled(L=1.0, T=1.0, M=1.0):
    from galerkin.mesh import Mesh
    base = rc.plate_mesh(1)
    mesh = Mesh(base.nodes * L, base.triangles, base.boundary, base.boundary_edges)
    nu, rho, U = NU * L * L / T, M / L ** 3, L / T
    if L == T == 1.0:                   # another mass unit is another density: the call m1 makes, made once
        result = m1(rho)
    else:
        result = solve_rans_spalart_allmaras_2d(
            mesh, mass_density=rho, dynamic_viscosity=rho * nu, wall_tags=("plate",),
            prescribed_velocity={"inflow": (U, 0.0), "symmetry": (None, 0.0)},
            prescribed_spalart_allmaras_working_variable={"inflow": 3 * nu}, initial_velocity=(U, 0.0),
            characteristic_velocity=U)
    return dict(steps=result.iteration_count, velocity=result.velocity * (T / L),
                nt=result.spalart_allmaras_working_variable * (T / (L * L)), pressure=result.pressure * (L * T * T / M),
                cf=np.asarray(result.skin_friction_coefficient["plate"]))


@pytest.fixture(scope="module")
def unit_base():
    return _scaled()


UNIT_CASES = [(u, f) for u in "LTM" for f in (2.0 ** -10, 2.0 ** 10)]


@pytest.mark.slow
@pytest.mark.parametrize("unit,factor", UNIT_CASES, ids=[f"{u}=2^{int(np.log2(f))}" for u, f in UNIT_CASES])
def test_u1_powers_of_two_are_bit_identical(unit_base, unit, factor, record_property):
    r = _scaled(**{unit: factor})
    record_property("steps", (r["steps"], unit_base["steps"]))
    assert r["steps"] == unit_base["steps"]
    for name in ("velocity", "nt", "pressure", "cf"):
        assert np.array_equal(r[name], unit_base[name]), name


DECIMAL_CASES = [(u, f) for u in "LTM" for f in (1e-3, 1e3)]


@pytest.mark.slow
@pytest.mark.parametrize("unit,factor", DECIMAL_CASES, ids=[f"{u}={f:g}" for u, f in DECIMAL_CASES])
def test_u2_powers_of_ten_regression_pins(unit_base, unit, factor, record_property):
    r = _scaled(**{unit: factor})
    diffs = {name: float(np.max(np.abs(r[name] - unit_base[name])) / np.max(np.abs(unit_base[name])))
             for name in ("velocity", "nt", "pressure", "cf")}
    record_property("steps", (r["steps"], unit_base["steps"]))
    record_property("relative_differences", diffs)
    record_property("registered_met", r["steps"] == unit_base["steps"] and all(v <= REGISTERED for v in diffs.values()))
    # a regression pin set after the measurement (post hoc), not the registered criterion and not an accuracy gate;
    # the step count is recorded above, not compared (it depends on the CPU kernel)
    assert all(v <= U2_PIN_RELATIVE for v in diffs.values()), diffs


@functools.lru_cache(maxsize=None)
def m1(density):
    """The solve on the first level at a density, made once; the tests only read it."""
    return _solve(1, density)


def test_u0_penalty_momentum_rows_scale_with_density():
    mesh = rc.plate_mesh(1)
    def problem(rho):
        return gr._Problem(mesh, rho, rho * NU, {"inflow": (1.0, 0.0)}, {"inflow": 3 * NU}, ("plate",),
                           None, None, None)
    one, eight = problem(1.0), problem(8.0)
    rng = np.random.default_rng(0)
    Le = rng.standard_normal((len(one.cip_dofs), 36))
    Le[:, 12:18] = np.abs(Le[:, 12:18]) * 1e-5
    Le[:, 30:36] = np.abs(Le[:, 30:36]) * 1e-5
    a, b = one.cip_residual(Le), eight.cip_residual(Le)
    velocity = np.r_[0:12, 18:30]
    nt = np.r_[12:18, 30:36]
    assert np.array_equal(b[:, velocity], 8.0 * a[:, velocity])
    assert np.array_equal(b[:, nt], a[:, nt])


def test_the_penalty_jacobian_is_the_derivative_of_its_residual():
    """The matrix is written by hand but for one slope: every column against a complex step of the residual itself, with nt
    where the penalty's weight follows it (and below zero, where it does not)."""
    problem = gr._Problem(rc.plate_mesh(1), 8.0, 8.0 * NU, {"inflow": (1.0, 0.0)}, {"inflow": 3 * NU}, ("plate",), None, None, None)
    rng = np.random.default_rng(1)
    Le = rng.standard_normal((len(problem.cip_dofs), 36))
    Le[:, 12:18] = rng.uniform(-3, 20, (len(Le), 1)) * NU * rng.uniform(0.9, 1.1, (len(Le), 6))
    Le[:, 30:36] = NU * rng.uniform(-3, 20, (len(Le), 6))
    J = problem.cip_jacobian(Le)
    for column in range(36):
        step = np.zeros((1, 36), dtype=complex)
        step[0, column] = 1e-30j
        slope = problem.cip_residual(Le + step).imag / 1e-30
        for rows in (np.r_[0:12, 18:30], np.r_[12:18, 30:36]):
            size = np.abs(slope[:, rows]).max()
            assert np.abs(J[:, rows, column] - slope[:, rows]).max() <= 1e-12 * size, (column, size)


@pytest.mark.slow
@pytest.mark.parametrize("density", [1e-4, 1e4], ids=["k=1e-4", "k=1e4"])
def test_u1_mass_unit(density, record_property):
    diffs = _relative(m1(density), m1(1.0), density)
    record_property("relative_differences", diffs)
    record_property("registered_met", all(v <= REGISTERED for v in diffs.values()))
    assert all(v <= REGRESSION for v in diffs.values()), diffs


@pytest.mark.slow
@pytest.mark.parametrize("density", [1e-3, 1e3, 2.0 ** -10, 2.0 ** 10], ids=["k=1e-3", "k=1e3", "k=2^-10", "k=2^10"])
def test_u1_mass_unit_more_scales(density, record_property):
    diffs = _relative(m1(density), m1(1.0), density)
    record_property("relative_differences", diffs)
    record_property("registered_met", all(v <= REGISTERED for v in diffs.values()))
    assert all(v <= REGRESSION for v in diffs.values()), diffs


@pytest.mark.slow
@pytest.mark.parametrize("density", [998.0, 1.2], ids=["water", "air"])
def test_u4_real_density(density, record_property):
    diffs = _relative(m1(density), m1(1.0), density)
    record_property("relative_differences", diffs)
    record_property("registered_met", all(v <= REGISTERED for v in diffs.values()))
    assert all(v <= REGRESSION for v in diffs.values()), diffs


@pytest.mark.slow
def test_u4_water_on_m2_has_no_backflow(record_property):
    result = _solve(2, 998.0)
    cf = result.skin_friction_coefficient["plate"]
    cf097 = rc.wall_value(result, "plate", 0.97)[0]
    record_property("negative_cf_points", int(np.sum(cf < 0)))
    record_property("cf_097", float(cf097))
    assert np.sum(cf < 0) == 0
    assert abs(cf097 - CF_M2_RHO1) <= 1e-6 * CF_M2_RHO1
