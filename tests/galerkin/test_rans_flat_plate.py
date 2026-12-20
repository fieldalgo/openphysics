# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.rans on the zero-pressure-gradient flat plate (validation; checks registered 2026-12-20, amendment 1).

Domain x in [-0.33, 2], y in [0, 1]; plate on y = 0, 0 <= x <= 2; symmetry upstream; inflow u = (1, 0), nt = 3 nu;
do-nothing top and outflow. Nested meshes M1 < M2 < M3 (rans_cases.plate_mesh). Fully turbulent at nu = 2e-7
(Re = 5e6 per metre); laminar limit at nu = 1e-5.

Asserted here:

- V3: laminar limit on M3: nt == 0 to 1e-14 nu; c_f against Blasius 0.664 Re_x^-1/2 at x = 0.25, 0.5, 1, 1.5
  within 2 %.
- N2 (plate part): two turbulent runs on M1 are bit-identical.
- The turbulent M1 solve converges (normalized residual <= 1e-8); its skin friction against Coles-Fernholz and
  its eddy-viscosity peak are recorded, not judged.

Registered and not met (docs/validation/registered-not-met.md): the turbulent checks T1 (c_f against
Coles-Fernholz on M3), T2 (momentum integral on M3), T3a/T3b (law of the wall on M3), T4 (c_f grid convergence
M1-M3), T5 (eddy-viscosity peak on M3) and N1 (every plate solve converges). The turbulent solve converges on M1
only; on M2 it converges to a solution with reversed near-wall flow (negative c_f near x = 0.7-0.95), so no
valid M2 or M3 turbulent solution exists to judge. The turbulent flat plate is a documented limit of the module.
"""
import hashlib

import numpy as np
import pytest

import rans_cases as rc
from galerkin.rans import solve_rans_spalart_allmaras_2d

pytestmark = pytest.mark.slow
NU = 2e-7


@pytest.fixture(scope="module")
def plate_m1():
    return solve_rans_spalart_allmaras_2d(rc.plate_mesh(1), **rc.plate_conditions(NU))


def test_turbulent_m1_converges_and_its_skin_friction_is_recorded(plate_m1, record_property):
    r = plate_m1
    record_property("steps", r.iteration_count)
    record_property("final_residual", float(r.residual_history[-1]))
    out = {}
    for x in (0.5, 0.97, 1.5, 1.9):
        cf, _tau = rc.wall_value(r, "plate", x)
        ue, theta, _d = rc.boundary_layer(r, x, 1, NU)
        out[x] = (cf, float(rc.coles_fernholz(ue * theta / NU)), ue * theta / NU)
    record_property("m1_cf_cf_coles_fernholz_retheta", out)
    y, _u, nut = rc.profile(r, 0.97, 1, NU)
    record_property("m1_nut_peak_over_d99", float(y[np.argmax(nut)]) / rc.boundary_layer(r, 0.97, 1, NU)[2])
    assert r.residual_history[-1] <= 1e-8
    assert all(np.isfinite(v[0]) for v in out.values())


def test_n2_plate_runs_are_bit_identical(plate_m1):
    def digest(r):
        h = hashlib.sha256()
        for a in (r.velocity, r.pressure, r.spalart_allmaras_working_variable):
            h.update(np.ascontiguousarray(a).tobytes())
        return h.hexdigest()
    again = solve_rans_spalart_allmaras_2d(rc.plate_mesh(1), **rc.plate_conditions(NU))
    assert digest(again) == digest(plate_m1)


def test_v3_laminar_limit_is_blasius(record_property):
    nu = 1e-5
    kw = rc.plate_conditions(nu)
    kw["prescribed_spalart_allmaras_working_variable"] = {"inflow": 0.0}
    r = solve_rans_spalart_allmaras_2d(rc.plate_mesh(3), **kw)
    assert r.residual_history[-1] <= 1e-8
    assert np.max(np.abs(r.spalart_allmaras_working_variable)) <= 1e-14 * nu
    out = {}
    for x in (0.25, 0.5, 1.0, 1.5):
        cf, _tau = rc.wall_value(r, "plate", x)
        out[x] = cf / (0.664 / np.sqrt(x / nu))
    record_property("cf_over_blasius", out)
    for x, ratio in out.items():
        assert abs(ratio - 1) <= 0.02, (x, ratio)
