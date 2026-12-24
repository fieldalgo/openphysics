# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.richards3d: the slow gates of its registration (TRSs, TRTs, PHs, SP3s), and the default gates moved
here for the time budget of the default suite in the registered order (section 9: SP1 first; see
docs/packages/galerkin/richards3d.md), with the reported 2 x 2 Celia column. Bounds are the registered ones;
iteration counts are printed, never asserted. The cases are built in richards3d_cases.py.
"""
import math

import numpy as np
import pytest

import richards3d_cases as c
import richards_references as rr
from test_richards3d import (balanced, celia_measures, iterations, m2, order, report, sp1_measures)

pytestmark = pytest.mark.slow


def test_trss_tracy_steady_at_32(record_property):
    d = {n: c.tracy_steady(n)[2] for n in (16, 32)}
    orders = {"l2": order(d[16]["l2"], d[32]["l2"]), "max": order(d[16]["max"], d[32]["max"])}
    report(record_property, "trss", {"errors": d, "orders_16_32": orders})
    balanced(record_property, "trss_32", c.tracy_steady(32)[1])
    iterations(record_property, "trss_32", c.tracy_steady(32)[1])
    assert d[32]["l2"] <= 1.6e-3 and orders["l2"] >= 1.85 and orders["max"] >= 1.6


def test_trts_tracy_transient_at_12_and_16(record_property):
    e = {n: c.tracy_transient(n, 100)[2] for n in (8, 12, 16)}
    report(record_property, "trts", {"l2_and_max": e})
    for n in (12, 16):
        r = c.tracy_transient(n, 100)[1]
        iterations(record_property, f"trts_{n}", r)
        m1 = float(np.max(np.abs(r.mass_balance_residual)))
        report(record_property, f"m1_m2_trts_{n}", {"m1": m1, "m2": m2(r)})
        assert m1 <= 1e-9 and m2(r) <= 1e-9
    assert e[12][0.2][0] <= 2.6e-2 and e[12][1.0][0] <= 1.4e-2
    assert e[16][0.2][0] <= 1.85e-2 and e[16][1.0][0] <= 9e-3
    assert e[8][1.0][0] > e[12][1.0][0] > e[16][1.0][0]


def test_phs_philip_at_32(record_property):
    d = {n: c.philip(n)[2] for n in (16, 32)}
    orders = {"l2": order(d[16]["l2"], d[32]["l2"]), "max": order(d[16]["max"], d[32]["max"])}
    report(record_property, "phs", {"errors": d, "orders_16_32": orders})
    balanced(record_property, "phs_32", c.philip(32)[1])
    iterations(record_property, "phs_32", c.philip(32)[1])
    assert orders["l2"] >= 1.9 and orders["max"] >= 1.8


def test_sp3s_the_partial_pool_refined(record_property):
    coarse = c.dam_measures(*c.dam(5.0, 20, 10, 12, 1.0, 0.5), 5.0, (20, 10, 12), 1.0)
    mesh, r = c.dam(5.0, 40, 20, 24, 1.0, 0.5)
    fine = c.dam_measures(mesh, r, 5.0, (40, 20, 24), 1.0)
    o = order(coarse["identity_defect"], fine["identity_defect"])
    report(record_property, "sp3s", {"coarse": coarse, "fine": fine, "order": o})
    iterations(record_property, "sp3s", r)
    balanced(record_property, "sp3s", r)
    assert fine["a_reported"] and fine["d_state"] and o >= 1


@pytest.mark.parametrize("alpha", [10.0, 20.0])
def test_sp3s_the_partial_pool_at_larger_alpha(alpha, record_property):
    mesh, r = c.dam(alpha, 20, 10, 12, 1.0, 0.5)
    m = c.dam_measures(mesh, r, alpha, (20, 10, 12), 1.0)
    report(record_property, f"sp3s_{alpha:g}", m)
    iterations(record_property, f"sp3s_{alpha:g}", r)
    balanced(record_property, f"sp3s_{alpha:g}", r)
    assert m["a_reported"] and m["d_state"]


# -- moved from the default file for its time (section 9), bounds unchanged -------------------------------------
def test_sp1_lysimeter_seepage(record_property):
    mesh, r, area = c.lysimeter()
    m = sp1_measures(mesh, r, area)
    m["d_max_error_m"] = float(np.max(np.abs(np.asarray(r.pressure_head[-1])
                                             - rr.water_table_steady_head(rr.SY_SOIL, 0.5e-5, mesh.nodes[:, 2]))))
    m1 = float(np.max(np.abs(r.mass_balance_residual)))
    m["m1"], m["m2"] = m1, m2(r)
    report(record_property, "sp1", m)
    iterations(record_property, "sp1", r)
    assert m["a"] and m["b"] and m["c_ratio_minus_1"] <= 1e-6 and m["d_max_error_m"] <= 4e-4
    assert abs(m["first_active_units"] - 8.88) <= 0.1 and m["all_active_at_end"]
    assert len(np.asarray(r.seepage_nodes["z0"])) == 4
    assert m1 <= 1e-9 and m["m2"] <= 1e-9


def test_cel_two_by_two_column_reported(record_property):
    """Amendment 1, the review's answers: a 2 x 2 column beside CEL, reported with no gate (here for its time)."""
    mesh, r, area = c.celia(cells=2)
    m = celia_measures(mesh, r, area)
    m["m1"] = float(np.max(np.abs(r.mass_balance_residual)))
    report(record_property, "cel_2x2", m)
    iterations(record_property, "cel_2x2", r)
