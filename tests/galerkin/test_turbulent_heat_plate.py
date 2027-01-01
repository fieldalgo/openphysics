# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.turbulent_heat on the turbulent flat plate (validation; checks registered 2026-12-23 before the module
was written; slow).

The RANS plate of test_rans_flat_plate (nu = 2e-7, U = 1, M1 -> M2 -> M3 sequenced), heated from the leading edge at
a constant wall temperature (turbulent_heat_cases), Pr = 0.71, Pr_t = 0.85 (0.9 recorded), P2 and P1 temperature.

Registered and met (asserted):
- T4: at x = 0.97 on M3 (P2), T+ against Pr y+ for y+ <= 2 within 2 %.

Recorded, registered and not met (docs/validation/registered-not-met.md):
- T1: local St at x = 0.5, 0.97, 1.5, 1.9 on M3 within 11 % of Lienhard's correlation (Eq. 6.111 of A Heat Transfer
  Textbook, v6.00, with White's c_f).
- T2: the analogy factor s = 2 St / c_f within 3 % of an independent boundary-layer marching solution of the same model
  (SA, Pr_t 0.85; computed outside galerkin, five grids, second order): S_MARCHING.
- T3: St(0.97) on M1, M2, M3: the differences fall and the last is within 2 %.

Regression pins (fixed after the measurement, post hoc; not accuracy gates): St on M3 (P2, Pr_t 0.85) within 1e-4
relative of ST_M3_PIN.
"""
import warnings

import numpy as np
import pytest

import rans_cases as rc
import turbulent_heat_cases as hc
from galerkin.rans import solve_rans_spalart_allmaras_2d

pytestmark = [pytest.mark.slow,
              pytest.mark.filterwarnings("ignore::galerkin.turbulent_heat.TurbulentHeatExperimentalWarning",
                                         "ignore::galerkin.turbulent_heat.TurbulentHeatResolutionWarning",
                                         "ignore::galerkin.rans.RansExperimentalWarning")]

XS = np.array([0.5, 0.97, 1.5, 1.9])
ST_LIENHARD = np.array([1.7869e-3, 1.5937e-3, 1.4838e-3, 1.4281e-3])
S_MARCHING = np.array([1.2146, 1.2126, 1.2113, 1.2107])                 # Pr_t 0.85
ST_M3_PIN = np.array([1.9383e-3, 1.7677e-3, 1.6593e-3, 1.5840e-3])     # P2, Pr_t 0.85 (post hoc)


FLOW_WARNED = {}


@pytest.fixture(scope="module")
def plates():
    out, prev = {}, None
    for level in (1, 2, 3):
        kw = rc.plate_conditions(hc.NU)
        if prev is not None:
            p = prev
            kw["initial_velocity"] = lambda x, y: p.evaluate(
                np.column_stack([x.ravel(), y.ravel()]))["velocity"].reshape(x.shape + (2,))
            kw["initial_spalart_allmaras_working_variable"] = lambda x, y: p.evaluate(
                np.column_stack([x.ravel(), y.ravel()]))["spalart_allmaras_working_variable"].reshape(x.shape)
        mesh = rc.plate_mesh(level)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            prev = flow = solve_rans_spalart_allmaras_2d(mesh, **kw)
        FLOW_WARNED[level] = [str(w.message) for w in caught]
        out[level] = (mesh, flow, {(order, prt): hc.heat_on_plate(flow, mesh, prandtl_t=prt, order=order)
                                   for order in (1, 2) for prt in (0.85, 0.9)})
    return out


def test_t1_t2_t3_are_recorded(plates, record_property):
    mesh, flow, heats = plates[3]
    cf = hc.friction(flow, XS)
    for (order, prt), r in heats.items():
        st = hc.stanton(r, mesh, XS)
        record_property(f"P{order}_prt{prt}_st", st.tolist())
        record_property(f"P{order}_prt{prt}_st_over_lienhard", (st / ST_LIENHARD - 1).tolist())
        record_property(f"P{order}_prt{prt}_s", (2 * st / cf).tolist())
        if prt == 0.85:
            record_property(f"P{order}_s_over_marching", (2 * st / cf / S_MARCHING - 1).tolist())
    for order in (1, 2):
        st97 = [hc.stanton(plates[level][2][(order, 0.85)], plates[level][0], np.array([0.97]))[0] for level in (1, 2, 3)]
        record_property(f"P{order}_t3_st097", st97)


def test_t4_thermal_sublayer(plates, record_property):
    import galerkin._electrostatics_p2 as p2
    mesh, flow, heats = plates[3]
    r = heats[(2, 0.85)]
    space = p2.space(mesh)
    nodes = np.asarray(mesh.nodes, dtype=float)
    coords = np.concatenate([nodes, 0.5 * (nodes[space.edges[:, 0]] + nodes[space.edges[:, 1]])])
    tau = float(np.interp(0.97, flow.wall_points["plate"][:, 0], flow.wall_shear_stress["plate"]))
    u_tau = np.sqrt(abs(tau) / hc.RHO)
    x, q = hc.wall_heat_flux(r, mesh)
    t_tau = float(np.interp(0.97, x, q)) / (hc.RHO * hc.C_P * u_tau)
    x_col = coords[np.argmin(np.abs(coords[:, 0] - 0.97)), 0]
    col = np.isclose(coords[:, 0], x_col, rtol=0, atol=1e-12)
    y, temperature = coords[col, 1], np.asarray(r.temperature)[col]
    order = np.argsort(y)
    y_plus = y[order] * u_tau / hc.NU
    ratio = (1.0 - temperature[order]) / t_tau / (hc.PR * np.where(y_plus > 0, y_plus, 1.0))
    sel = (y_plus > 0) & (y_plus <= 2)
    record_property("ratio", ratio[sel].tolist())
    assert sel.sum() >= 3
    assert np.all(np.abs(ratio[sel] - 1) <= 0.02)


def test_regression_pin_of_the_m3_stanton_numbers(plates):
    mesh, _flow, heats = plates[3]
    st = hc.stanton(heats[(2, 0.85)], mesh, XS)
    assert np.allclose(st, ST_M3_PIN, rtol=1e-4, atol=0)         # a regression pin (post hoc), not an accuracy gate


def test_the_finest_flow_warns_that_its_wall_shear_alternates(plates):
    """Post hoc (2027-01-01): the M3 flow's wall shear alternates from edge to edge by about +-3 % (see
    test_rans_flat_plate); the wall heat flux has no such check."""
    says = {level: any("alternates from one wall edge to the next" in m for m in FLOW_WARNED[level]) for level in plates}
    assert says == {1: False, 2: False, 3: True}

