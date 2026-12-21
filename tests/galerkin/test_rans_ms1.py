# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.rans on MS1 (Eca et al. 2007, as stated by Rumsey and Thomas 2008): code verification on stretched
wall cells (checks V4 and V5 registered 2026-12-21).

V4 (L2 orders >= 2.0 over n = 8, 16, 32) and V5 (the wall drag on n = 32 within 1 % of 16 ln(2) nu / sqrt(pi)) are
registered and not met: from the start nt = 0 (amendment 1) the n = 16 solve does not converge (normalized residual
0.46 after 400 steps), so there is no n = 16 or n = 32 solution to judge (docs/validation/registered-not-met.md).

Asserted here (regression guards, not registered criteria): the published reference, the typed exact solution
against it, and the n = 8 solve started from the exact fields (amendment 2). From nt = 0 the pseudo-transient path
depends on rounding (154 to 286 steps on Linux with other BLAS kernels or a 1e-12 change of the start, and no
convergence within 400 steps on macOS arm64), while every converged run gives the same solution; from the exact
fields it converges in 6 to 8 steps.
"""
import numpy as np

import rans_cases as rc


def test_ms1_n8_converges_and_its_drag_is_recorded(record_property):
    exact = rc.ms1()
    result, _e, mesh = rc.solve_ms1(8, exact, start="exact")
    record_property("steps", result.iteration_count)
    record_property("errors", rc.l2_errors(result, exact, mesh))
    record_property("drag", rc.wall_drag(result))
    assert result.residual_history[-1] <= 1e-8


def test_ms1_n8_converges_quickly_from_a_perturbed_exact_start(record_property):
    result, _e, _mesh = rc.solve_ms1(8, start="exact", velocity_scale=1.0 + 1e-3)
    record_property("steps", result.iteration_count)
    assert result.residual_history[-1] <= 1e-8
    assert result.iteration_count <= 20, result.iteration_count


def test_v5_reference_is_the_published_drag():
    # 16 ln 2 nu / sqrt(pi) = 6.25706270620e-6 for nu = 1e-6 (Rumsey and Thomas 2008, section 3)
    assert abs(rc.ms1()["drag"] - 6.25706270620e-6) <= 1e-11 * 6.25706270620e-6


def test_v5_the_typed_ms1_has_the_published_drag():
    # the wall drag of the typed exact solution, int nu du/dy(x, 0) dx / (1/2) by Gauss-Legendre in x and a
    # one-sided difference in y (u = erf(sigma y / x) is linear to 1e-15 over 1e-9), against the published value
    exact = rc.ms1()
    xg, wg = np.polynomial.legendre.leggauss(20)
    x = 0.75 + 0.25 * xg
    h = 1e-9
    dudy = (exact["velocity"](x, np.full_like(x, h))[:, 0] - exact["velocity"](x, np.zeros_like(x))[:, 0]) / h
    drag = 0.25 * np.sum(wg * exact["viscosity"] * dudy) / 0.5
    assert abs(drag - 6.25706270620e-6) <= 1e-6 * 6.25706270620e-6, drag
