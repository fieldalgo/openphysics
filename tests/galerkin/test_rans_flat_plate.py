# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.rans on the zero-pressure-gradient flat plate (validation; checks registered 2026-12-20 and judged again
2026-12-21 with the metric-tensor SUPG and the gradient-jump penalty of the second stage).

Domain x in [-0.33, 2], y in [0, 1]; plate on y = 0, 0 <= x <= 2; symmetry upstream; inflow u = (1, 0), nt = 3 nu;
do-nothing top and outflow. Nested meshes M1 < M2 < M3 (rans_cases.plate_mesh), solved in sequence (each mesh
starts from the previous solution). Fully turbulent at nu = 2e-7 (Re = 5e6 per metre); laminar limit at nu = 1e-5.

Asserted (met):
- V3: laminar limit on M3: nt == 0 to 1e-14 nu; c_f against Blasius at x = 0.25, 0.5, 1, 1.5 within 2 %.
- N1: every turbulent solve (M1, M2, M3) converges (normalized residual <= 1e-8).
- T3a: sublayer y+ <= 2 at x = 0.97 on M3: |u+/y+ - 1| <= 2 %. T3b: log layer 50 <= y+ <= 300: u+ against
  (1/0.41) ln y+ + 5.0 within 4 %.
- T5: the largest nu_t/nu at x = 0.97 on M3 lies between 0.1 and 0.9 delta_99.
- N2 (plate part): two turbulent runs on M1 are bit-identical.

Recorded, registered and not met (docs/validation/registered-not-met.md):
- T1: c_f on M3 against Coles-Fernholz at the computed Re_theta within 5 %.
- T2: the momentum integral d theta/dx against c_f/2 on M3 within 3 %.
- T4: c_f(0.97) on M1, M2, M3: the differences fall and |c_f(M3) - c_f(M2)| <= 2 %.
T1 and T2 are recorded with the registered theta (boundary_layer) and, post hoc, with theta integrated only up to the
edge of the layer (boundary_layer_to_edge).
"""
import hashlib
import warnings

import numpy as np
import pytest

import rans_cases as rc
from galerkin.rans import solve_rans_spalart_allmaras_2d

pytestmark = pytest.mark.slow
NU = 2e-7


def _sequenced(previous):
    kw = rc.plate_conditions(NU)
    if previous is not None:
        p = previous
        kw["initial_velocity"] = lambda x, y: p.evaluate(
            np.column_stack([x.ravel(), y.ravel()]))["velocity"].reshape(x.shape + (2,))
        kw["initial_spalart_allmaras_working_variable"] = lambda x, y: p.evaluate(
            np.column_stack([x.ravel(), y.ravel()]))["spalart_allmaras_working_variable"].reshape(x.shape)
    return kw


WARNED = {}


@pytest.fixture(scope="module")
def plates():
    out, previous = {}, None
    for level in (1, 2, 3):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            previous = out[level] = solve_rans_spalart_allmaras_2d(rc.plate_mesh(level), **_sequenced(previous))
        WARNED[level] = [str(w.message) for w in caught]
    return out


def test_the_finest_plate_warns_that_its_wall_shear_alternates(plates):
    """Post hoc (2027-01-01): on M3 the wall shear alternates from edge to edge by about +-3 % over 79 % of the plate
    (M2 +-0.5 %), so the c_f values of T1 and T4 are single points on that sawtooth; M1 and M2 stay quiet."""
    says = {level: any("alternates from one wall edge to the next" in m for m in WARNED[level]) for level in plates}
    assert says == {1: False, 2: False, 3: True}


def test_n1_every_turbulent_plate_solve_converges(plates, record_property):
    record_property("steps", {k: r.iteration_count for k, r in plates.items()})
    for r in plates.values():
        assert r.residual_history[-1] <= 1e-8


def test_t1_t2_t4_are_recorded(plates, record_property):
    r = plates[3]
    t1 = {}
    for x in (0.5, 0.97, 1.5, 1.9):
        cf, _tau = rc.wall_value(r, "plate", x)
        row = {"cf": cf}
        for name, layer in (("registered", rc.boundary_layer), ("post_hoc_edge", rc.boundary_layer_to_edge)):
            ue, theta, _d = layer(r, x, 3, NU)
            ref = float(rc.coles_fernholz(ue * theta / NU))
            row[name] = {"re_theta": ue * theta / NU, "coles_fernholz": ref, "relative": cf / ref - 1}
        t1[x] = row
    record_property("t1", t1)
    t2 = {}
    for x in (0.5, 0.97, 1.5):
        cf, _tau = rc.wall_value(r, "plate", x)
        row = {"half_cf": cf / 2}
        for name, layer in (("registered", rc.boundary_layer), ("post_hoc_edge", rc.boundary_layer_to_edge)):
            slope = (layer(r, x + 0.05, 3, NU)[1] - layer(r, x - 0.05, 3, NU)[1]) / 0.1
            row[name] = {"dtheta_dx": slope, "relative": slope / (cf / 2) - 1}
        t2[x] = row
    record_property("t2", t2)
    cf = [rc.wall_value(plates[k], "plate", 0.97)[0] for k in (1, 2, 3)]
    record_property("t4_cf_097", cf)
    record_property("t4_m3_m2_relative", abs(cf[2] - cf[1]) / abs(cf[2]))
    assert all(np.isfinite(v["cf"]) for v in t1.values())


def test_t3_law_of_the_wall(plates, record_property):
    r = plates[3]
    _cf, tau = rc.wall_value(r, "plate", 0.97)
    ut = np.sqrt(tau)
    y, u, _nut = rc.profile(r, 0.97, 3, NU, sub=16)
    yp, up = y * ut / NU, u / ut
    sub = (yp > 0) & (yp <= 2)
    log = (yp >= 50) & (yp <= 300)
    assert sub.sum() >= 3 and log.sum() >= 5
    dev_sub = np.abs(up[sub] / yp[sub] - 1)
    law = np.log(yp[log]) / 0.41 + 5.0
    dev_log = np.abs(up[log] - law) / law
    record_property("t3a_max", float(dev_sub.max()))
    record_property("t3b_max", float(dev_log.max()))
    assert dev_sub.max() <= 0.02, dev_sub.max()                                   # T3a
    assert dev_log.max() <= 0.04, dev_log.max()                                   # T3b


def test_t5_eddy_viscosity_peak_inside_the_layer(plates, record_property):
    r = plates[3]
    y, _u, nut = rc.profile(r, 0.97, 3, NU)
    _ue, _theta, d99 = rc.boundary_layer(r, 0.97, 3, NU)
    peak = float(y[np.argmax(nut)])
    record_property("peak_over_d99", peak / d99)
    assert 0.1 * d99 <= peak <= 0.9 * d99, (peak, d99)


def test_n2_plate_runs_are_bit_identical(plates):
    def digest(r):
        h = hashlib.sha256()
        for a in (r.velocity, r.pressure, r.spalart_allmaras_working_variable):
            h.update(np.ascontiguousarray(a).tobytes())
        return h.hexdigest()
    again = solve_rans_spalart_allmaras_2d(rc.plate_mesh(1), **rc.plate_conditions(NU))
    assert digest(again) == digest(plates[1])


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
