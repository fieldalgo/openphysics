# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The second-order check of a linear static frame (``galerkin._frame_second_order``) against closed forms and a
published curved cantilever."""
import math

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.optimize import brentq

from galerkin import frame3d as gf
from galerkin._frame_second_order import _solve
from galerkin.kernels import frame_moments_lack, linear_frame_is_enough, second_order_frame

SECTION = gf.rectangle_section(width=0.01, height=0.01, poisson_ratio=0.3)
E, INERTIA, AREA = 2e11, 1e-8 / 12.0, 1e-4
EI = E * INERTIA


def _chain(points, orientation=(0, 0, 1), section=SECTION, young=E, shear=E / 2.6, released=None):
    released = released or {}
    return [gf.Member(i, i + 1, section=section, youngs_modulus=young, shear_modulus=shear, orientation=orientation,
                      released=released.get(i, ())) for i in range(len(points) - 1)]


def _straight(n, length=1.0):
    x = np.zeros((n + 1, 3))
    x[:, 0] = np.linspace(0.0, length, n + 1)
    return x


def test_a_curved_cantilever_out_of_its_plane():
    # Bathe and Bolourchi (1979): a 45 degree bend of radius 100 and unit square section, E = 1e7, G = 5e6, under an
    # end force of 600 across its plane: the end at (47.2, 15.9, 53.4)
    t = np.linspace(0.0, math.pi / 4.0, 9)
    x = np.stack([100.0 * np.sin(t), 100.0 * (1.0 - np.cos(t)), 0.0 * t], 1)
    unit = gf.rectangle_section(width=1.0, height=1.0, poisson_ratio=0.0)
    linear = gf.solve_frame_3d(x, _chain(x, section=unit, young=1e7, shear=5e6), held={0: "clamped"},
                               force={8: (0.0, 0.0, 600.0)})
    found = second_order_frame(linear)
    assert found["stable"] and found["converged"]
    assert np.allclose((x + found["displacement"])[-1], (47.2, 15.9, 53.4), atol=0.6)
    assert not linear_frame_is_enough(linear)


@pytest.mark.parametrize("angle", [0.5, 3.0])
def test_an_end_moment_bends_a_cantilever_into_an_arc(angle):
    x = _straight(12)
    linear = gf.solve_frame_3d(x, _chain(x), held={0: "clamped"}, moment={12: (0.0, 0.0, angle * EI)})
    moved = second_order_frame(linear)["displacement"][-1]
    assert np.allclose(moved, (math.sin(angle) / angle - 1.0, (1.0 - math.cos(angle)) / angle, 0.0), atol=2e-3)


@pytest.mark.parametrize("ratio", [-2.0, 0.5, 0.9])
def test_an_axial_force_on_a_loaded_beam(ratio):
    # a pinned beam under a small uniform load q and an axial force of ratio times Euler's load
    x = _straight(10)
    p, q = ratio * math.pi ** 2 * EI, 0.1
    linear = gf.solve_frame_3d(x, _chain(x), held={0: "pinned", 10: ("uy", "uz", "rx")}, force={10: (-p, 0.0, 0.0)},
                               line_force_density={i: (0.0, q, 0.0) for i in range(10)})
    u = math.sqrt(abs(p) / EI) / 2.0
    sec = 1.0 / math.cos(u) if p > 0 else 1.0 / math.cosh(u)
    sign = 1.0 if p > 0 else -1.0
    exact = 5.0 * q / (384.0 * EI) * 12.0 * (2.0 * sec - 2.0 - sign * u ** 2) / (5.0 * u ** 4)
    found = second_order_frame(linear)
    assert found["stable"]
    assert found["displacement"][5, 1] == pytest.approx(exact, rel=6e-3)
    assert not linear_frame_is_enough(linear)


def test_a_straight_column_is_stable_up_to_its_buckling_load():
    x = _straight(8)
    for ratio, stable in ((0.5, True), (0.97, True), (1.03, False), (3.0, False)):
        linear = gf.solve_frame_3d(x, _chain(x), held={0: "clamped"},
                                   force={8: (-ratio * math.pi ** 2 / 4.0 * EI, 0.0, 0.0)})
        assert second_order_frame(linear)["stable"] is stable
        assert not linear_frame_is_enough(linear) or ratio < 1.0


def test_two_shallow_bars_against_their_closed_form():
    # two pinned bars of half span 1 and rise h: P = 2 E A (h - w)/l (l0 - l)/l0 at the apex displacement w down
    rise, l0 = 0.05, math.hypot(1.0, 0.05)
    x = np.array([[-1.0, 0.0, 0.0], [0.0, rise, 0.0], [1.0, 0.0, 0.0]])
    bars = [gf.Member(0, 1, section=SECTION, youngs_modulus=E, kind="truss"),
            gf.Member(1, 2, section=SECTION, youngs_modulus=E, kind="truss")]

    def force(w):
        now = math.hypot(1.0, rise - w)
        return 2.0 * E * AREA * (rise - w) / now * (l0 - now) / l0

    for p in (100.0, 500.0):
        w = brentq(lambda w: force(w) - p, 0.0, 0.4 * rise)
        linear = gf.solve_frame_3d(x, bars, held={0: "pinned", 1: ("uz",), 2: "pinned"}, force={1: (0.0, -p, 0.0)})
        found = second_order_frame(linear)
        assert found["displacement"][1, 1] == pytest.approx(-w, rel=1e-6)
        assert found["change"] == pytest.approx(w / -linear.displacement[1, 1] - 1.0, rel=1e-6)


def test_a_hinge_carries_no_moment_on_the_deformed_frame():
    # (the members' local y is the global z here) two cantilevers joined by a hinge, loaded there: each is a cantilever under half the force
    n = 8
    x = _straight(2 * n, 2.0)
    held = {0: "clamped", 2 * n: ("uy", "uz", "rx", "ry", "rz")}
    linear = gf.solve_frame_3d(x, _chain(x, released={n - 1: (("ry", "end"),)}), held=held,
                               force={n: (0.0, 2.0 * 0.4 * EI, 0.0)})
    alone = _straight(n)
    half = gf.solve_frame_3d(alone, _chain(alone), held={0: "clamped"}, force={n: (0.0, 0.4 * EI, 0.0)})
    two, one = second_order_frame(linear)["displacement"][n], second_order_frame(half)["displacement"][n]
    assert np.allclose(two, one, atol=2e-6)


def test_loads_inside_members_keep_their_directions():
    # a uniform load on the members, as a segment load, and as it is; a load inside a member against one on a node
    x = _straight(8)
    q = (0.0, 2.0 * EI, 0.0)
    uniform = gf.solve_frame_3d(x, _chain(x), held={0: "clamped"}, line_force_density={i: q for i in range(8)})
    pieces = gf.solve_frame_3d(x, _chain(x), held={0: "clamped"}, line_loads={i: [(0.0, 0.125, q, q)] for i in range(8)})
    a, b = (second_order_frame(r)["displacement"] for r in (uniform, pieces))
    assert np.allclose(a, b, atol=1e-8)
    long = np.delete(x, 3, axis=0)
    inside = gf.solve_frame_3d(long, _chain(long), held={0: "clamped"}, point_forces={2: [(0.125, q)]})
    node = gf.solve_frame_3d(x, _chain(x), held={0: "clamped"}, force={3: q})
    a, b = second_order_frame(inside)["displacement"][-1], second_order_frame(node)["displacement"][-1]
    assert np.allclose(a, b, atol=2e-3 * np.abs(b).max())


def test_a_small_load_needs_no_second_solve_and_changes_nothing():
    x = _straight(4)
    linear = gf.solve_frame_3d(x, _chain(x), held={0: "clamped"}, force={4: (0.0, 1e-3 * EI, 0.0)})
    assert linear_frame_is_enough(linear)
    assert abs(second_order_frame(linear)["change"]) < 1e-5


@pytest.mark.parametrize("kind", ["definite", "indefinite", "unsymmetric", "zero on the diagonal"])
def test_the_sparse_solve_is_right_where_no_pivoting_is_not_enough(kind):
    random = np.random.default_rng(3)
    n = 40
    half = random.normal(size=(n, n)) * (random.random((n, n)) < 0.2)
    matrix = half + half.T + 0.1 * np.eye(n)
    if kind == "definite":
        matrix = half @ half.T + np.eye(n)
    elif kind == "unsymmetric":
        matrix = matrix + 0.3 * half
    elif kind == "zero on the diagonal":
        np.fill_diagonal(matrix, 0.0)
    right = random.normal(size=n)
    assert _solve(sp.csr_matrix(matrix), right) == pytest.approx(np.linalg.solve(matrix, right), rel=1e-7)


@pytest.mark.parametrize("parts", [1, 5])
@pytest.mark.parametrize("load", ["ends", "uniform"])
def test_what_an_axial_force_adds_to_a_columns_moment(parts, load):
    near = 0.01 if parts == 1 else 0.004
    # a pinned column at 0.19 of Euler's load: equal end moments grow by 1/cos w, a uniform load's by 2 (1/cos w - 1)/w^2
    x, p, w = _straight(parts), 0.19 * math.pi ** 2 * EI, math.pi / 2.0 * math.sqrt(0.19)
    kw = {"moment": {0: (0.0, 0.0, -1.0), parts: (0.0, 0.0, 1.0)}} if load == "ends" else {
        "line_force_density": {i: (0.0, 1.0, 0.0) for i in range(parts)}}
    grows = 1.0 / math.cos(w) if load == "ends" else 2.0 * (1.0 / math.cos(w) - 1.0) / w ** 2
    linear = gf.solve_frame_3d(x, _chain(x), held={0: "pinned", parts: ("uy", "uz", "rx")}, force={parts: (-p, 0.0, 0.0)}, **kw)
    lacks, share = frame_moments_lack(linear, np.zeros(parts, dtype=int))
    assert lacks == pytest.approx([1.0 - 1.0 / grows], abs=near)
    top = 1.0 if load == "ends" else 1.0 / 8.0
    bending = top * grows * 0.005 / INERTIA                          # the stress of the moment, over that and the axial one
    assert share == pytest.approx([bending * (1.0 - 1.0 / grows) / (bending + p / AREA)], abs=near)


def test_a_tie_and_a_column_far_from_buckling_lack_nothing():
    x = _straight(2)
    for ratio in (-0.5, 0.01):
        linear = gf.solve_frame_3d(x, _chain(x), held={0: "pinned", 2: ("uy", "uz", "rx")}, line_force_density={
            0: (0.0, 1.0, 0.0), 1: (0.0, 1.0, 0.0)}, force={2: (-ratio * math.pi ** 2 * EI, 0.0, 0.0)})
        assert not np.any(frame_moments_lack(linear, [0, 0]))
