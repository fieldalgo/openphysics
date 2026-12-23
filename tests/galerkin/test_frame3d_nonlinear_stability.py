# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d.solve_frame_3d_nonlinear under arc length: limit points, snap-through and snap-back.

Gates of the large-displacement pre-registration (with its amendments 1 and 2), thresholds as registered:
- G11, the von Mises two-bar truss against its closed form P = 2 EA z (1/l − 1/L0): path points on the curve to
  1e-10 relative, both limit loads ±3.8108719041808e-4 and apex deflections 0.0423607465169 and 0.1576392534831 to
  1e-6 relative, both "limit";
- G12, Lee's frame at 10, 20, 40 and 80 elements per member: the path passes the upper load limit, a displacement
  limit and the lower load limit and rises again; both limits detected as "limit"; the upper limits converge
  monotonically and |λ40 − λ80| ≤ 1e-3 λ80 (40 and 80 are slow);
- G13, Williams' toggle at 7, 14, 28 and 56 elements per member: ψ = 0.0247 rises monotonically without an indicator
  change to an apex deflection of twice the rise; ψ = 0.02985 has a maximum then a minimum, both "limit"; P_max
  converges monotonically and changes by at most 1e-3 from 28 to 56 (28 and 56 are slow).
"""
import math

import numpy as np
import pytest

import frame3d_nonlinear_cases as cases
from galerkin.frame3d import solve_frame_3d_nonlinear


# ------------------------------------------------------------------------------------------- G11

def truss_path():
    nodes, members, held, loads = cases.two_bar_truss()
    return solve_frame_3d_nonlinear(nodes, members, held=held, control="arc_length",
                                    arc_length=dict(initial=0.01, maximum=0.02, max_steps=200,
                                                    stop_displacement=(2, "uy", -0.25)), **loads)


def truss_measures(r):
    """G11's measured values: the largest relative distance of a path point from the curve, and per limit point
    (load factor error, apex deflection error) relative to the closed form, its kind, and the same at the
    bracket's midpoint instead of the interpolated zero."""
    w = -r.displacement[:, 2, 1]
    p = cases.truss_load(w)
    path = float(np.max(np.abs(r.load_factor - p)) / np.max(np.abs(p)))
    points = []
    for cp, (p_ref, w_ref) in zip(r.critical_points, cases.TRUSS_LIMITS):
        mid = float(np.mean(cp.bracket_load_factor))
        points.append(dict(kind=cp.kind, load=abs(cp.load_factor - p_ref) / abs(p_ref),
                           deflection=abs(-cp.displacement[2, 1] - w_ref) / w_ref,
                           load_midpoint=abs(mid - p_ref) / abs(p_ref), bracket_width=cp.bracket_width))
    return path, points, float(np.max(np.abs(r.displacement[:, 2, 0])))


def test_g11_the_two_bar_truss_follows_its_closed_form_through_both_limits():
    r = truss_path()
    path, points, sideways = truss_measures(r)
    assert path <= 1e-10                                            # G11: on the curve to 1e-10
    assert len(points) == 2 and sideways == 0.0
    for p in points:
        assert p["kind"] == "limit"                                 # G11: both "limit"
        assert p["load"] <= 1e-6 and p["deflection"] <= 1e-6, p     # G11: 1e-6 relative
    assert r.load_factor.min() < 0 < r.load_factor.max()            # the path crossed λ = 0 between the limits


# ------------------------------------------------------------------------------------------- G12

_LEE = {}


def lee(n):
    """Lee's frame by arc length to λ = 2 after the lower limit; the step scales with √n (the scaled norm sums over
    the nodes)."""
    if n not in _LEE:
        nodes, members, held, loads, node = cases.lee_frame(n)
        s = math.sqrt(n / 10.0)
        r = solve_frame_3d_nonlinear(nodes, members, held=held, control="arc_length",
                                     arc_length=dict(initial=5.0 * s, maximum=20.0 * s, stop_load_factor=2.0,
                                                     max_steps=400), **loads)
        _LEE[n] = (r, node)
    return _LEE[n]


def lee_traversal(r, node):
    """(upper limit index, displacement limit index, lower limit index) along the path: λ's maximum, then the
    maximum of the loaded point's downward deflection v (snap-back: v falls after it), then λ's minimum."""
    lam = r.load_factor
    v = -r.displacement[:, node, 1]
    upper = int(np.argmax(lam[: int(np.argmin(lam))]))
    lower = int(np.argmin(lam))
    turn = upper + int(np.argmax(v[upper:lower]))
    return upper, turn, lower


@pytest.mark.parametrize("n", [10, 20])
def test_g12_lee_frame_is_traversed_through_both_limits(n):
    r, node = lee(n)
    upper, turn, lower = lee_traversal(r, node)
    v = -r.displacement[:, node, 1]
    assert 0 < upper < turn < lower < len(r.load_factor) - 1
    assert v[turn] > v[turn + 1] and np.min(v[turn:lower]) < v[turn]       # the displacement limit (snap-back)
    assert r.load_factor[-1] >= 2.0 and r.load_factor[lower] < 0           # λ rises again after the lower limit
    kinds = [(p.kind, p.load_factor) for p in r.critical_points]
    assert [k for k, _ in kinds] == ["limit", "limit"], kinds               # G12: each detected as "limit"
    assert kinds[0][1] > 0 > kinds[1][1] and r.warnings == ()


@pytest.mark.slow
def test_g12_lee_frame_upper_limit_converges():
    lam = [lee(n)[0].critical_points[0].load_factor for n in (10, 20, 40, 80)]
    diffs = np.abs(np.diff(lam))
    assert np.all(np.diff(diffs) < 0), lam                                 # G12: differences fall monotonically
    assert abs(lam[2] - lam[3]) <= 1e-3 * lam[3]                           # G12: |λ40 − λ80| ≤ 1e-3 λ80
    for n in (40, 80):
        assert [p.kind for p in lee(n)[0].critical_points] == ["limit", "limit"]


# ------------------------------------------------------------------------------------------- G13

_TOGGLE = {}


def toggle(n, angle):
    if (n, angle) not in _TOGGLE:
        nodes, members, held, loads, apex, rise = cases.toggle(n, angle)
        r = solve_frame_3d_nonlinear(nodes, members, held=held, control="arc_length",
                                     arc_length=dict(initial=0.02, maximum=0.1, max_steps=400,
                                                     stop_displacement=(apex, "uy", -2.0 * rise)), **loads)
        _TOGGLE[(n, angle)] = (r, apex, rise)
    return _TOGGLE[(n, angle)]


@pytest.mark.parametrize("n", [7, 14])
def test_g13_the_shallower_toggle_rises_monotonically(n):
    r, apex, rise = toggle(n, 0.0247)
    assert -r.displacement[-1, apex, 1] >= 2.0 * rise
    assert np.all(np.diff(r.load_factor) > 0)                               # G13: λ monotonic
    assert np.all(r.negative_eigenvalue_count == 0) and np.all(r.determinant_sign == 1)   # no indicator change
    assert r.critical_points == ()


@pytest.mark.parametrize("n", [7, 14])
def test_g13_the_deeper_toggle_snaps_through(n):
    r, apex, rise = toggle(n, 0.02985)
    kinds = [(p.kind, p.load_factor) for p in r.critical_points]
    assert [k for k, _ in kinds] == ["limit", "limit"], kinds               # G13: both "limit"
    assert kinds[0][1] > kinds[1][1] > 0                                    # a maximum, then a minimum
    assert -r.critical_points[0].displacement[apex, 1] < -r.critical_points[1].displacement[apex, 1]


@pytest.mark.slow
def test_g13_the_snap_load_converges():
    p = [toggle(n, 0.02985)[0].critical_points[0].load_factor for n in (7, 14, 28, 56)]
    diffs = np.abs(np.diff(p))
    assert np.all(np.diff(diffs) < 0), p                                   # G13: differences fall monotonically
    assert abs(p[2] - p[3]) <= 1e-3 * p[3]                                 # G13: 28 vs 56 within 1e-3
    for n in (28, 56):
        r, apex, rise = toggle(n, 0.0247)
        assert np.all(np.diff(r.load_factor) > 0) and np.all(r.negative_eigenvalue_count == 0)
        assert [c.kind for c in toggle(n, 0.02985)[0].critical_points] == ["limit", "limit"]
