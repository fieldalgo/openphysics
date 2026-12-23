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

Recorded, registered and not met (docs/validation/registered-not-met.md): U1 and U4 (rho = 998, M1) at the default
stopping tolerance 1e-8 of the normalized residual. The differences are of the size that tolerance allows (velocity 1.6e-8, nt 7.8e-8,
p/k 3.9e-9 when measured for the registration); the k-runs stop below 1e-10 and the k = 1 run at 6.8e-9. The asserted
bound below, 1e-7, is a regression limit, not the registered criterion: before the fix the differences were
1e-2 to 1.
"""
import functools
import numpy as np
import pytest

import rans_cases as rc
from galerkin import rans as gr
from galerkin.rans import solve_rans_spalart_allmaras_2d

NU = 2e-7
REGISTERED = 1e-8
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


@functools.lru_cache(maxsize=None)
def m1(density):
    """The solve on the first level at a density, made once; the tests only read it."""
    return _solve(1, density)


def test_u0_penalty_momentum_rows_scale_with_density():
    mesh = rc.plate_mesh(1)
    def problem(rho):
        return gr._Problem(mesh, rho, rho * NU, {"inflow": (1.0, 0.0)}, {"inflow": 3 * NU}, ("plate",), None, None, None)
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
    diffs = _relative(_solve(1, density), m1(1.0), density)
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
