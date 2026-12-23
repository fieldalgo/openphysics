# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Acceptance of galerkin.buckling3d on Euler columns, against the Engesser shear-corrected column load.

Square steel columns b = 10 mm, L/b = 20 and 40, P2 meshes of n = 1, 2, 4 cells across (and (L/b) n
along). Criteria, fixed before the first run: at n = 4 the two lowest load factors within 0.5 % of the
Engesser load (the two bending planes give a near-double pair), observed order >= 3 between the three
meshes, Richardson tail d2/15 <= 1e-4, and the centre line's lateral mode within 1e-2 of the Engesser mode.
The pinned-pinned columns meet every criterion. The clamped-free columns meet accuracy, tail and mode.
Registered, not met (measured, not asserted; the criterion is unchanged): the clamped-free order >= 3 over
n = 1, 2, 4. Measured 2.138 and 2.215 (L/b = 20) and 2.103 and 2.175 (L/b = 40), for lambda1 and lambda2:
2.138 < 3, 2.215 < 3, 2.103 < 3, 2.175 < 3. See the module's documentation.
"""
import numpy as np
import pytest

import buckling3d_cases as C
from galerkin import buckling3d

pytestmark = pytest.mark.slow

CASES = [(slender, kind) for slender in (20, 40) for kind in ("pinned-pinned", "clamped-free")]


@pytest.fixture(scope="module")
def solved():
    """{(L/b, kind): {n: (mesh, result)}}, n = 1, 2, 4."""
    return {case: {n: C.column_case(case[0], n, case[1]) for n in (1, 2, 4)} for case in CASES}


def factors(solved, case, k):
    return [solved[case][n][1].load_factor[k] for n in (1, 2, 4)]


@pytest.mark.parametrize("case", CASES, ids=[f"L/b={s} {k}" for s, k in CASES])
@pytest.mark.parametrize("k", [0, 1], ids=["lambda1", "lambda2"])
def test_the_finest_mesh_is_within_half_a_percent_of_engesser(solved, case, k):
    rel = factors(solved, case, k)[2] / C.engesser(*case) - 1
    assert abs(rel) <= 5e-3, rel


@pytest.mark.parametrize("case", CASES, ids=[f"L/b={s} {k}" for s, k in CASES])
@pytest.mark.parametrize("k", [0, 1], ids=["lambda1", "lambda2"])
def test_the_richardson_tail_is_small(solved, case, k):
    _, tail = C.order_and_tail(factors(solved, case, k))
    assert tail <= 1e-4, tail


@pytest.mark.parametrize("case", [c for c in CASES if c[1] == "pinned-pinned"], ids=["L/b=20", "L/b=40"])
@pytest.mark.parametrize("k", [0, 1], ids=["lambda1", "lambda2"])
def test_pinned_columns_converge_at_order_three_or_more(solved, case, k):
    order, _ = C.order_and_tail(factors(solved, case, k))
    assert order >= 3, order


@pytest.mark.parametrize("case", CASES, ids=[f"L/b={s} {k}" for s, k in CASES])
@pytest.mark.parametrize("k", [0, 1], ids=["mode1", "mode2"])
def test_the_centre_line_follows_the_engesser_mode(solved, case, k):
    m, r = solved[case][4]
    assert C.centre_mode(m, r.buckling_displacement[k], *case) <= 1e-2


def test_the_clamped_columns_low_order_comes_from_poissons_ratio(solved, monkeypatch):
    """Registered cause check of the clamped-free order: with nu = 0 the clamped face no longer holds back a lateral
    strain. Then lambda1 converges at order >= 3 over n = 1, 2, 4 and lies at most half as far from Engesser."""
    held = factors(solved, (20, "clamped-free"), 0)[2] / C.engesser(20, "clamped-free") - 1
    monkeypatch.setattr(C, "NU", 0.0)
    monkeypatch.setattr(C, "G", C.E / 2)
    monkeypatch.setattr(C, "KAPPA", C.R.cowper_shear_correction(poisson_ratio=0.0, kind="rectangle"))
    values = [C.column_case(20, n, "clamped-free")[1].load_factor[0] for n in (1, 2, 4)]
    first, last = values[0] - values[1], values[1] - values[2]
    assert first * last > 0 and min(abs(first), abs(last)) > 1e-9 * values[2]       # else the order is not decidable
    free = values[2] / C.engesser(20, "clamped-free") - 1
    print("nu = 0:", values, np.log2(first / last), free, "against", held)
    assert np.log2(first / last) >= 3
    assert abs(free) <= 0.5 * abs(held)


def test_a_wrong_prestress_scale_is_seen(monkeypatch):
    """sigma0 x 1.01 moves lambda1 of the L/b = 20 pinned column by about 1 %, outside the 0.5 % band."""
    original = buckling3d.prestress_state

    def scaled(*a, **k):
        sigma, static = original(*a, **k)
        return 1.01 * sigma, static

    monkeypatch.setattr(buckling3d, "prestress_state", scaled)
    rel = C.column_case(20, 4, "pinned-pinned")[1].load_factor[0] / C.engesser(20, "pinned-pinned") - 1
    assert abs(rel) > 5e-3, rel


def test_a_deviatoric_only_prestress_is_seen(monkeypatch):
    """Dropping sigma0's mean stress triples lambda1 of the L/b = 20 pinned column."""
    original = buckling3d.prestress_state

    def deviatoric(*a, **k):
        sigma, static = original(*a, **k)
        mean = np.trace(sigma, axis1=-2, axis2=-1) / 3
        return sigma - mean[..., None, None] * np.eye(3), static

    monkeypatch.setattr(buckling3d, "prestress_state", deviatoric)
    rel = C.column_case(20, 4, "pinned-pinned")[1].load_factor[0] / C.engesser(20, "pinned-pinned") - 1
    assert abs(rel) > 5e-3, rel
