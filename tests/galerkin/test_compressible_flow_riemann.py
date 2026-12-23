# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow on Toro's Riemann problems against the exact solution (gates R1, R2, R3, U1 and D1
registered 2026-12-22, with amendment 1; docs/packages/galerkin/compressible_flow.md)."""
import time

import numpy as np
import pytest

import compressible_cases as cc


def _ladder(case, record_property, levels=(100, 200, 400)):
    errors = []
    for n in levels:
        start = time.perf_counter()
        result, mesh, (rho, _u, _p) = cc.shock_tube(case, n)
        errors.append(cc.l1(cc.cell_areas(mesh), result.density[-1], rho))
        record_property(f"n{n}", {"l1_rho": errors[-1], "seconds": round(time.perf_counter() - start, 1),
                                  "steps": result.step_count,
                                  "first_order_cell_stages": result.first_order_cell_stages,
                                  "max_abs_v": float(np.abs(result.velocity[-1][:, 1]).max()),
                                  "min_rho": float(result.density.min()), "min_p": float(result.pressure.min())})
    order = float(np.log2(errors[-2] / errors[-1]))
    record_property("order", order)
    return errors, order, result


def test_exact_riemann_solver_reproduces_toro_star_states():
    # Toro (2009), table 4.3: p* and u* of tests 1 to 3
    for case, (p_star, u_star) in {1: (0.30313, 0.92745), 2: (0.00189, 0.0), 3: (460.894, 19.5975)}.items():
        left, right, _ = cc.TORO[case]
        p, u = cc.star_state(left, right, 1.4)
        assert p == pytest.approx(p_star, rel=2e-4, abs=1e-5)
        assert u == pytest.approx(u_star, rel=2e-4, abs=1e-9)


def test_sod_coarse_regression(record_property):
    # regression guard at h = 1/100 (not a registered gate): L1 rel(rho) 9.1e-3 when written
    result, mesh, (rho, _u, _p) = cc.shock_tube(1, 100)
    error = cc.l1(cc.cell_areas(mesh), result.density[-1], rho)
    record_property("l1_rho", error)
    assert error <= 1.0e-2


@pytest.mark.slow
def test_r1_sod_ladder(record_property):
    errors, order, _ = _ladder(1, record_property)
    assert errors[-1] <= 1.0e-2
    assert order >= 0.6


@pytest.mark.slow
def test_r1_transverse_spread_with_periodic_sides(record_property):
    # amendment 1, item 4: same-type triangles (lower or upper of a split square) in a column agree to 1e-10
    result, mesh, _ = cc.shock_tube(1, 400, walls="periodic")
    spread = cc.column_spread(mesh, result.density[-1])
    record_property("spread", spread)
    record_property("max_abs_v", float(np.abs(result.velocity[-1][:, 1]).max()))
    assert spread <= 1e-10


@pytest.mark.slow
def test_r2_strong_shock_ladder(record_property):
    # the suite runs h = 1/100 -> 1/200; the registered h = 1/400 level (L1 4.4e-2, order 0.65) is a study run on the
    # page. Asserted here: completion and the order clause; the L1 bound belongs to h = 1/400 and is not asserted
    errors, order, _ = _ladder(3, record_property, levels=(100, 200))
    assert order >= 0.5


@pytest.mark.slow
def test_r3_near_vacuum_ladder(record_property):
    # the suite runs h = 1/100 -> 1/200; the registered h = 1/400 level (L1 5.8e-3) is a study run on the page
    errors, _order, result = _ladder(2, record_property, levels=(100, 200))
    assert result.density.min() > 0 and result.pressure.min() > 0
    assert errors[-1] <= 5.0e-2


def test_u1_unit_and_si_scaled_sod_agree(record_property):
    # amendment 1, item 1: the limiter's threshold is dimensionless, so a change of units changes nothing
    unit, _, _ = cc.shock_tube(1, 100)
    rs, ps, ls = 1.2, 1e5, 1e-3
    si, _, _ = cc.shock_tube(1, 100, scale=(rs, ps, ls))
    vs = np.sqrt(ps / rs)
    differences = {
        "rho": np.abs(si.density[-1] / rs - unit.density[-1]).max() / np.abs(unit.density[-1]).max(),
        "u": np.abs(si.velocity[-1][:, 0] / vs - unit.velocity[-1][:, 0]).max() / np.abs(unit.velocity[-1]).max(),
        "v": np.abs(si.velocity[-1][:, 1] / vs - unit.velocity[-1][:, 1]).max() / np.abs(unit.velocity[-1]).max(),
        "p": np.abs(si.pressure[-1] / ps - unit.pressure[-1]).max() / np.abs(unit.pressure[-1]).max()}
    record_property("differences", {k: float(v) for k, v in differences.items()})
    assert max(differences.values()) <= 1e-10


def test_d1_repeated_runs_are_bit_identical():
    first, _, _ = cc.shock_tube(1, 50)
    second, _, _ = cc.shock_tube(1, 50)
    for name in ("density", "velocity", "pressure", "density_residual"):
        assert np.array_equal(getattr(first, name), getattr(second, name)), name
    assert first.step_count == second.step_count
