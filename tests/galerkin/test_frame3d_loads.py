# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d with loads inside members and elastic springs at nodes: the gates registered before the
implementation (with amendment 1). Closed forms are Timoshenko (bending plus shear) unless noted."""

import math

import numpy as np
import pytest
from scipy.optimize import brentq

from galerkin.frame3d import (Member, circle_section, rectangle_section, solve_frame_3d, solve_frame_buckling_3d,
                              solve_frame_modes_3d)

E, NU, RHO = 210e9, 0.3, 7850.0
G = E / (2 * (1 + NU))
SEC = rectangle_section(width=0.1, height=0.3, poisson_ratio=NU)
IY, IZ = SEC.second_moment_of_area
KY, KZ = SEC.shear_correction_factor
A = SEC.cross_section_area
H_FIBRE = 0.15                                   # the rectangle's corner section points sit at z = ±h/2


def rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-300))


def beam(length, n=1, sec=SEC, **kw):
    nodes = np.array([[length * i / n, 0.0, 0.0] for i in range(n + 1)])
    members = [Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, mass_density=RHO,
                      orientation=(0.0, 1.0, 0.0), **kw) for i in range(n)]
    return nodes, members


SS = {0: ("ux", "uy", "uz", "rx"), 1: ("uy", "uz")}                # simply supported in both planes
PLANES = {"z": (2, IY, KZ), "y": (1, IZ, KY)}


def families(r):
    return {"displacement": r.displacement, "rotation": r.rotation,
            "force": np.concatenate([r.normal_force.ravel(), r.shear_force.ravel(), r.reaction_force.ravel()]),
            "moment": np.concatenate([r.torsional_moment.ravel(), r.bending_moment.ravel(),
                                      r.reaction_moment.ravel()])}


def same(a, b, bound):
    fa, fb = families(a), families(b)
    for key in fa:
        assert rel(fa[key], fb[key]) <= bound, key


# ----------------------------------------------------------------------------- P: point loads

@pytest.mark.parametrize("fraction", (0.3, 0.7))
@pytest.mark.parametrize("plane", ("z", "y"))
def test_p1_cantilever_point_force(plane, fraction):
    comp, i_, k_ = PLANES[plane]
    length, p = 2.0, 1e4
    a = fraction * length
    nodes, members = beam(length)
    load = np.zeros(3)
    load[comp] = -p
    r = solve_frame_3d(nodes, members, held={0: "clamped"}, point_forces={0: [(a, load)]}, stations=21)
    tip = p * a ** 2 * (3 * length - a) / (6 * E * i_) + p * a / (k_ * G * A)
    assert abs(-r.displacement[1, comp] / tip - 1) <= 1e-10
    x = r.position[0]
    bend = np.where(x <= a, p * x ** 2 * (3 * a - x) / (6 * E * i_), p * a ** 2 * (3 * x - a) / (6 * E * i_))
    shear = np.where(x <= a, p * x, p * a) / (k_ * G * A)
    assert rel(-r.station_displacement[0, :, comp], bend + shear) <= 1e-10


def test_p2_simply_supported_point_force():
    length, p = 2.0, 2e4
    a = 0.35 * length                                   # no station at a (11 stations)
    b = length - a
    nodes, members = beam(length)
    r = solve_frame_3d(nodes, members, held=SS, point_forces={0: [(a, (0.0, 0.0, -p))]})
    assert abs(r.reaction_force[0, 2] / (p * b / length) - 1) <= 1e-10
    assert abs(r.reaction_force[1, 2] / (p * a / length) - 1) <= 1e-10
    under = p * a ** 2 * b ** 2 / (3 * E * IY * length) + p * a * b / (KZ * G * A * length)
    assert np.min(np.abs(r.position[0] - a)) > 1e-3                 # no station at a
    value, x, _ = r.largest_normal_stress(0)
    assert abs(abs(value) / ((p * a * b / length) * H_FIBRE / IY) - 1) <= 1e-12 and abs(x - a) <= 1e-12
    # the deflection under the load: a split at a with the load as a nodal force (L4 checks this equivalence)
    split = solve_frame_3d(np.array([[0.0, 0, 0], [length, 0, 0], [a, 0, 0]]),
                           [Member(0, 2, section=SEC, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0)),
                            Member(2, 1, section=SEC, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0))],
                           held=SS, force={2: (0.0, 0.0, -p)})
    assert abs(-split.displacement[2, 2] / under - 1) <= 1e-10
    assert np.max(np.abs(split.displacement[:2] - r.displacement)) <= 1e-10 * np.max(np.abs(split.displacement))


def test_p3_simply_supported_point_moment():
    length, c = 2.0, 5e3
    a = 0.4 * length
    nodes, members = beam(length)
    r = solve_frame_3d(nodes, members, held=SS, point_moments={0: [(a, (0.0, c, 0.0))]}, stations=21)
    assert abs(abs(r.reaction_force[0, 2]) / (c / length) - 1) <= 1e-10
    assert abs(r.reaction_force[0, 2] + r.reaction_force[1, 2]) <= 1e-10 * c / length
    x = r.position[0]
    expect = np.where(x < a, c * x / length, c * (length - x) / length)
    assert rel(np.abs(r.bending_moment[0, :, 0]), expect) <= 1e-10
    before = r.bending_moment[0, x < a, 0][-1]
    after = r.bending_moment[0, x > a, 0][0]
    assert np.sign(before) != np.sign(after)                       # the jump of C at a


def test_p4_axial_and_torsional_point_loads():
    length, p, t = 3.0, 4e4, 2e3
    a = 0.25 * length
    b = length - a
    nodes, members = beam(length)
    r = solve_frame_3d(nodes, members, held={0: "clamped", 1: "clamped"}, point_forces={0: [(a, (p, 0.0, 0.0))]},
                       point_moments={0: [(a, (t, 0.0, 0.0))]})
    assert abs(r.reaction_force[0, 0] / (-p * b / length) - 1) <= 1e-10
    assert abs(r.reaction_force[1, 0] / (-p * a / length) - 1) <= 1e-10
    assert abs(r.reaction_moment[0, 0] / (-t * b / length) - 1) <= 1e-10
    assert abs(r.reaction_moment[1, 0] / (-t * a / length) - 1) <= 1e-10


def test_p5_a_station_on_a_point_load_reports_the_value_after_it():
    length, p = 2.0, 2e4
    nodes, members = beam(length)
    r = solve_frame_3d(nodes, members, held=SS, point_forces={0: [(length / 2, (0.0, 0.0, -p))]}, stations=11)
    assert r.position[0, 5] == length / 2
    vz = r.shear_force[0, :, 1]
    assert abs(vz[5] - vz[6]) <= 1e-12 * p and abs(vz[4] + vz[5]) <= 1e-12 * p
    assert abs(abs(vz[5]) / (p / 2) - 1) <= 1e-12
    value, x, _ = r.largest_normal_stress(0)
    assert abs(abs(value) / ((p * length / 4) * H_FIBRE / IY) - 1) <= 1e-12 and abs(x - length / 2) <= 1e-12


# ----------------------------------------------------------------------------- L: linear and partial loads

def test_l1_triangular_load_on_a_simply_supported_beam():
    length, w0 = 3.0, 1.2e4
    nodes, members = beam(length)
    r = solve_frame_3d(nodes, members, held=SS, line_force_density={0: [(0.0, 0.0, 0.0), (0.0, 0.0, -w0)]})
    assert abs(r.reaction_force[0, 2] / (w0 * length / 6) - 1) <= 1e-12
    assert abs(r.reaction_force[1, 2] / (w0 * length / 3) - 1) <= 1e-12
    value, x, _ = r.largest_normal_stress(0)
    m_max = w0 * length ** 2 / (9 * math.sqrt(3))
    assert abs(abs(value) / (m_max * H_FIBRE / IY) - 1) <= 1e-12 and abs(x / (length / math.sqrt(3)) - 1) <= 1e-12


@pytest.mark.parametrize("rising", (False, True))
def test_l2_cantilever_under_a_triangular_load(rising):
    length, w0 = 2.0, 1e4
    nodes, members = beam(length)
    ends = [(0.0, 0.0, 0.0), (0.0, 0.0, -w0)] if rising else [(0.0, 0.0, -w0), (0.0, 0.0, 0.0)]
    r = solve_frame_3d(nodes, members, held={0: "clamped"}, line_force_density={0: ends})
    if rising:
        tip = 11 * w0 * length ** 4 / (120 * E * IY) + w0 * length ** 2 / (3 * KZ * G * A)
    else:
        tip = w0 * length ** 4 / (30 * E * IY) + w0 * length ** 2 / (6 * KZ * G * A)
    assert abs(-r.displacement[1, 2] / tip - 1) <= 1e-10


def test_l3_partial_uniform_load():
    length, w, a, b = 4.0, 8e3, 0.5, 1.75
    nodes, members = beam(length)
    r = solve_frame_3d(nodes, members, held=SS, line_loads={0: [(a, b, (0.0, 0.0, -w), (0.0, 0.0, -w))]},
                       stations=9)
    total = w * (b - a)
    right = total * (a + b) / 2 / length
    left = total - right
    assert abs(r.reaction_force[0, 2] / left - 1) <= 1e-10 and abs(r.reaction_force[1, 2] / right - 1) <= 1e-10
    mid = length / 2
    m_mid = left * mid - w * (b - a) * (mid - (a + b) / 2)            # the load lies left of midspan
    assert r.position[0, 4] == mid
    assert abs(abs(r.bending_moment[0, 4, 0]) / m_mid - 1) <= 1e-10


def _split_equivalent(length, a_point, seg, p, w, released=False):
    """One member with a point force at a_point and a uniform segment seg, against the member split at those
    positions with the point force as a nodal force and the segment as uniform loads on its parts."""
    cuts = sorted({0.0, length, a_point, *seg})
    nodes = np.array([[x, 0.0, 0.0] for x in cuts] + [[length + 1.5, 0.0, 0.0]])
    tail = len(cuts)
    rel_end = (("ry", "end"),) if released else ()
    parts = []
    for k in range(len(cuts) - 1):
        last = k == len(cuts) - 2
        parts.append(Member(k, k + 1, section=SEC, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0),
                            released=rel_end if last else ()))
    parts.append(Member(len(cuts) - 1, tail, section=SEC, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0)))
    q = {k: (0.0, 0.0, -w) for k in range(len(cuts) - 1) if seg[0] <= cuts[k] and cuts[k + 1] <= seg[1]}
    held = {0: "clamped", tail: ("ux", "uy", "uz", "rx")}
    split = solve_frame_3d(nodes, parts, held=held, force={cuts.index(a_point): (0.0, 0.0, -p)}, line_force_density=q)
    one_nodes = np.array([[0.0, 0, 0], [length, 0, 0], [length + 1.5, 0, 0]])
    one = solve_frame_3d(one_nodes,
                         [Member(0, 1, section=SEC, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0),
                                 released=rel_end),
                          Member(1, 2, section=SEC, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0))],
                         held={0: "clamped", 2: ("ux", "uy", "uz", "rx")},
                         point_forces={0: [(a_point, (0.0, 0.0, -p))]},
                         line_loads={0: [(seg[0], seg[1], (0.0, 0.0, -w), (0.0, 0.0, -w))]})
    big = np.max(np.abs(split.displacement))
    for i_one, i_split in ((0, 0), (1, len(cuts) - 1), (2, tail)):
        assert np.max(np.abs(one.displacement[i_one] - split.displacement[i_split])) <= 1e-10 * big
    # the field inside the one member meets the split's interior nodes
    return one, split, cuts


def test_l4_one_member_equals_the_member_split_at_its_loads():
    _split_equivalent(3.0, 1.1, (0.4, 2.2), 1.5e4, 6e3)


def test_l4b_the_same_with_a_hinge_at_the_loaded_members_end():
    one, split, _ = _split_equivalent(3.0, 1.1, (0.4, 2.2), 1.5e4, 6e3, released=True)
    assert abs(one.bending_moment[0, -1, 0]) <= 1e-9 * 1.5e4 * 3.0
    assert abs(one.bending_moment[0, -1, 0] - split.bending_moment[-2, -1, 0]) <= 1e-9 * 1.5e4 * 3.0


def test_l5_coincident_and_overlapping_loads_add():
    length = 2.0
    nodes, members = beam(length)
    held = {0: "clamped"}
    f1, f2 = np.array([0.0, 1e3, -4e3]), np.array([500.0, -2e3, 1e3])
    twice = solve_frame_3d(nodes, members, held=held, point_forces={0: [(0.7, f1), (0.7, f2)]})
    once = solve_frame_3d(nodes, members, held=held, point_forces={0: [(0.7, f1 + f2)]})
    same(twice, once, 1e-12)
    c1, c2 = np.array([300.0, -800.0, 200.0]), np.array([-100.0, 400.0, 900.0])
    twice = solve_frame_3d(nodes, members, held=held, point_moments={0: [(1.3, c1), (1.3, c2)]})
    once = solve_frame_3d(nodes, members, held=held, point_moments={0: [(1.3, c1 + c2)]})
    same(twice, once, 1e-12)
    q1, q2 = np.array([0.0, 0.0, -3e3]), np.array([0.0, 1e3, -1e3])
    overlap = solve_frame_3d(nodes, members, held=held, line_loads={0: [(0.2, 1.2, q1, q1), (0.8, 1.8, q2, q2)]})
    pieces = solve_frame_3d(nodes, members, held=held,
                            line_loads={0: [(0.2, 0.8, q1, q1), (0.8, 1.2, q1 + q2, q1 + q2), (1.2, 1.8, q2, q2)]})
    same(overlap, pieces, 1e-12)


# ----------------------------------------------------------------------------- K: springs

def test_k1_cantilever_on_a_rotational_spring():
    length, p = 1.5, 1e4
    nodes, members = beam(length)
    k = 3e7
    r = solve_frame_3d(nodes, members, held={0: ("ux", "uy", "uz", "rx", "rz")}, springs={0: {"ry": k}},
                       force={1: (0.0, 0.0, -p)})
    tip = p * length ** 3 / (3 * E * IY) + p * length / (KZ * G * A) + p * length ** 2 / k
    assert abs(-r.displacement[1, 2] / tip - 1) <= 1e-10
    assert abs(r.spring_moment[0, 1] / (p * length) - 1) <= 1e-10 or abs(r.spring_moment[0, 1] / (-p * length) - 1) <= 1e-10


def test_k2_beam_on_two_translational_springs():
    length, p, k = 2.0, 2e4, 5e6
    nodes, members = beam(length)
    r = solve_frame_3d(nodes, members, held={0: ("ux", "uy", "rx"), 1: ("uy",)}, springs={0: {"uz": k}, 1: {"uz": k}},
                       point_forces={0: [(length / 2, (0.0, 0.0, -p))]}, stations=11)
    assert abs(r.spring_force[0, 2] / (p / 2) - 1) <= 1e-10 and abs(r.spring_force[1, 2] / (p / 2) - 1) <= 1e-10
    mid = p / (2 * k) + p * length ** 3 / (48 * E * IY) + p * length / (4 * KZ * G * A)
    assert abs(-r.station_displacement[0, 5, 2] / mid - 1) <= 1e-10
    assert np.all(r.reaction_force[:, 2] == 0.0)


def _tip_spring(c):
    """A cantilever with a tip spring on uz of c times the tip's own stiffness 3EI/L^3, loaded at midspan."""
    length = 2.0
    nodes, members = beam(length)
    k_member = 3 * E * IY / length ** 3
    load = {0: [(1.0, (0.0, 0.0, -1e4))]}
    if c is None:
        return solve_frame_3d(nodes, members, held={0: "clamped", 1: ("uz",)}, point_forces=load)
    return solve_frame_3d(nodes, members, held={0: "clamped"}, springs={1: {"uz": c * k_member}}, point_forces=load)


def test_k3_zero_springs_and_the_held_limit():
    nodes, members = beam(2.0)
    a = solve_frame_3d(nodes, members, held={0: "clamped"}, force={1: (0.0, 0.0, -1e4)})
    b = solve_frame_3d(nodes, members, held={0: "clamped"}, force={1: (0.0, 0.0, -1e4)},
                       springs={1: {"uz": 0.0, "ry": 0.0}})
    for key in ("displacement", "rotation", "bending_moment", "reaction_force"):
        assert np.array_equal(getattr(a, key), getattr(b, key)), key
    held = _tip_spring(None)                 # the nodal translations are all zero: compare the field and rotations

    def error(c):
        r = _tip_spring(c)
        return max(rel(r.station_displacement, held.station_displacement), rel(r.rotation, held.rotation))

    errors = {c: error(c) for c in (1e7, 1e8)}
    assert errors[1e8] <= 1e-7
    assert 5 <= errors[1e7] / errors[1e8] <= 20


def _spring_column(kappa, parts=32):
    """Pinned top, base held in translation with rotational springs k = kappa EI/L on rx and ry; L/h = 2000."""
    h, length = 0.01, 20.0
    sec = rectangle_section(width=h, height=h, poisson_ratio=NU)
    ei = E * sec.second_moment_of_area[0]
    nodes = np.array([[0.0, 0.0, length * i / parts] for i in range(parts + 1)])
    members = [Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(1.0, 0.0, 0.0))
               for i in range(parts)]
    k = kappa * ei / length
    r = solve_frame_buckling_3d(nodes, members, held={0: ("ux", "uy", "uz", "rz"), parts: ("ux", "uy")},
                                springs={0: {"rx": k, "ry": k}}, force={parts: (0.0, 0.0, -1.0)}, mode_count=1)
    return r, ei, length


@pytest.mark.parametrize("kappa", (1.0, 10.0, 100.0))
def test_k4_buckling_of_a_column_on_a_rotational_spring(kappa):
    r, ei, length = _spring_column(kappa)
    root = brentq(lambda u: u * u * math.sin(u) - kappa * (u * math.cos(u) - math.sin(u)), math.pi + 1e-9, 4.4934)
    assert abs(r.load_factor[0] / (root ** 2 * ei / length ** 2) - 1) <= 1e-5


def test_k5_a_beam_on_a_spring_end_vibrates_at_the_root_of_its_frequency_equation():
    h, length, parts = 0.01, 20.0, 32
    sec = rectangle_section(width=h, height=h, poisson_ratio=NU)
    ei, rho_a = E * sec.second_moment_of_area[0], RHO * sec.cross_section_area
    k = 10 * ei / length ** 3
    nodes, members = beam(length, n=parts, sec=sec)
    r = solve_frame_modes_3d(nodes, members, held={0: ("ux", "uy", "uz", "rx"), parts: ("uy",)},
                             springs={parts: {"uz": k}}, mode_count=1)
    x = brentq(lambda t: ei * (t / length) ** 3 * (math.sin(t) / math.tanh(t) - math.cos(t)) - 2 * k * math.sin(t),
               1e-3, math.pi - 1e-9)
    f = (x / length) ** 2 * math.sqrt(ei / rho_a) / (2 * math.pi)
    assert abs(r.frequency[0] / f - 1) <= 1e-5


def _scaled_frame(scale):
    corners = scale * np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.2, 0.0, 1.0], [1.2, 0.8, 1.0]])
    orient = [(1.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.0, 0.0, 1.0)]
    sec = circle_section(radius=0.01 * scale, poisson_ratio=NU)
    nodes, members = [corners[0]], []
    for leg in range(3):
        for k in range(1, 5):
            nodes.append(corners[leg] + (corners[leg + 1] - corners[leg]) * k / 4)
            members.append(Member(len(nodes) - 2, len(nodes) - 1, section=sec, youngs_modulus=E, shear_modulus=G,
                                  orientation=orient[leg]))
    return np.array(nodes), members, len(nodes) - 1


@pytest.mark.parametrize("scale", (1e-5, 1.0, 1e3))
def test_k6_a_frame_held_only_by_springs(scale):
    nodes, members, tip = _scaled_frame(scale)
    kt, kr = 1e-2 * E * scale, 1e-2 * E * scale ** 3
    springs = {0: {**{c: kt for c in ("ux", "uy", "uz")}, **{c: kr for c in ("rx", "ry", "rz")}}}
    p = 1e-6 * E * scale ** 2
    r = solve_frame_3d(nodes, members, springs=springs, force={tip: (0.3 * p, -0.5 * p, -p)})
    ref_nodes, ref_members, _ = _scaled_frame(1.0)
    ref = solve_frame_3d(ref_nodes, ref_members, springs={0: {**{c: 1e-2 * E for c in ("ux", "uy", "uz")},
                                                              **{c: 1e-2 * E for c in ("rx", "ry", "rz")}}},
                         force={tip: (0.3e-6 * E, -0.5e-6 * E, -1e-6 * E)})
    assert rel(r.displacement / scale, ref.displacement) <= 1e-9
    assert rel(r.spring_force.sum(0), -np.array([0.3 * p, -0.5 * p, -p])) <= 1e-9
    with pytest.raises(ValueError, match="mechanism"):
        solve_frame_3d(nodes, members, force={tip: (0.3 * p, -0.5 * p, -p)})


# ----------------------------------------------------------------------------- B1, E, refusals

def test_b1_buckling_with_an_axial_point_force_at_mid_height():
    """A pinned column, P at the top and Q = P at mid-height inside a part (31 parts): N = P above, 2P below; the
    first factor against the root of the two-segment Euler-Bernoulli determinant."""
    h, length, parts = 0.01, 20.0, 31
    sec = rectangle_section(width=h, height=h, poisson_ratio=NU)
    ei = E * sec.second_moment_of_area[0]
    nodes = np.array([[0.0, 0.0, length * i / parts] for i in range(parts + 1)])
    members = [Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(1.0, 0.0, 0.0))
               for i in range(parts)]
    mid, a_local = divmod(length / 2, length / parts)
    r = solve_frame_buckling_3d(nodes, members, held={0: ("ux", "uy", "uz", "rz"), parts: ("ux", "uy")},
                                force={parts: (0.0, 0.0, -1.0)},
                                point_forces={int(mid): [(a_local, (0.0, 0.0, -1.0))]}, mode_count=1)

    def det(lam):
        n_up, n_low = lam, 2 * lam
        a1, a2 = math.sqrt(n_low / ei), math.sqrt(n_up / ei)
        half = length / 2

        def rows(alpha, x, n):
            s, c = math.sin(alpha * x), math.cos(alpha * x)
            w = [s, c, x, 1.0]
            dw = [alpha * c, -alpha * s, 1.0, 0.0]
            d2 = [-alpha ** 2 * s, -alpha ** 2 * c, 0.0, 0.0]
            d3 = [-alpha ** 3 * c, alpha ** 3 * s, 0.0, 0.0]
            shear = [ei * d3[j] + n * dw[j] for j in range(4)]
            return w, dw, d2, shear

        m = np.zeros((8, 8))
        w0, _, d20, _ = rows(a1, 0.0, n_low)
        m[0, :4], m[1, :4] = w0, d20
        wl, _, d2l, _ = rows(a2, length, n_up)
        m[2, 4:], m[3, 4:] = wl, d2l
        lo, hi = rows(a1, half, n_low), rows(a2, half, n_up)
        for k in range(4):
            m[4 + k, :4] = lo[k]
            m[4 + k, 4:] = [-v for v in hi[k]]
        return np.linalg.det(m)

    guess = r.load_factor[0]
    xs = np.linspace(0.5 * guess, 1.5 * guess, 401)
    vals = [det(x) for x in xs]
    roots = [brentq(det, xs[j], xs[j + 1]) for j in range(400) if np.sign(vals[j]) != np.sign(vals[j + 1])]
    exact = min(roots, key=lambda v: abs(v - guess))
    assert abs(guess / exact - 1) <= 1e-5


def test_e_equilibrium_of_a_mixed_space_frame():
    nodes = np.array([[0.0, 0, 0], [0, 0, 3], [4, 0.5, 3], [4, 0.5, 0], [2, 3, 3]])
    sec = SEC
    mem = [Member(0, 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(1, 0, 0)),
           Member(1, 2, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0, 0, 1)),
           Member(3, 2, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(1, 0, 0)),
           Member(2, 4, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0, 0, 1)),
           Member(1, 4, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0, 0, 1))]
    pf = {1: [(1.0, np.array([0.0, 2e3, -5e3])), (2.5, np.array([1e3, 0.0, 0.0]))], 3: [(0.8, np.array([0.0, 0.0, -3e3]))]}
    pm = {4: [(1.2, np.array([0.0, 1e3, 500.0]))]}
    ll = {1: [(0.5, 3.0, np.array([0.0, 0.0, -2e3]), np.array([0.0, 0.0, -4e3]))],
          4: [(0.0, 1.0, np.array([500.0, 0.0, -1e3]), np.array([0.0, 0.0, -1e3]))]}
    r = solve_frame_3d(nodes, mem, held={0: "clamped"}, springs={3: {"ux": 1e7, "uy": 1e7, "uz": 2e7, "ry": 1e6}},
                       force={4: (0.0, 1e3, 0.0)}, moment={2: (0.0, 0.0, 2e3)}, point_forces=pf, point_moments=pm,
                       line_loads=ll)
    force = r.applied_force.sum(0) + r.reaction_force.sum(0) + r.spring_force.sum(0)
    moment = (np.cross(nodes, r.applied_force + r.reaction_force + r.spring_force).sum(0) + r.applied_moment.sum(0)
              + r.reaction_moment.sum(0) + r.spring_moment.sum(0))
    scale = 1e4 * 5
    for i, items in pf.items():
        x0, d = nodes[mem[i].start], r.frame[i][0]
        for a, f in items:
            force += f
            moment += np.cross(x0 + a * d, f)
    for i, items in pm.items():
        for a, c in items:
            moment += c
    for i, items in ll.items():
        x0, d = nodes[mem[i].start], r.frame[i][0]
        for a, b, qa, qb in items:
            g, w = np.polynomial.legendre.leggauss(3)                 # exact for the quadratic x(t) x q(t)
            t = a + (b - a) * (g + 1) / 2
            w = w * (b - a) / 2
            q = qa[None, :] + (qb - qa)[None, :] * ((t - a) / (b - a))[:, None]
            force += w @ q
            moment += w @ np.cross(x0[None, :] + t[:, None] * d[None, :], q)
    assert np.linalg.norm(force) <= 1e-10 * scale
    assert np.linalg.norm(moment) <= 1e-10 * scale * 5


REFUSED = [
    ("a point force at the start", dict(point_forces={0: [(0.0, (0, 0, -1.0))]}), "strictly inside"),
    ("a point force past the end", dict(point_forces={0: [(2.5, (0, 0, -1.0))]}), "strictly inside"),
    ("a segment with a >= b", dict(line_loads={0: [(1.0, 1.0, (0, 0, -1.0), (0, 0, -1.0))]}), "a < b"),
    ("a segment outside the member", dict(line_loads={0: [(0.5, 2.5, (0, 0, -1.0), (0, 0, -1.0))]}), "within"),
    ("a spring on a held component", dict(springs={0: {"uz": 1e6}}), "held and has a spring"),
    ("a spring on a prescribed component", dict(held={0: ("ux", "uy", "rx", "ry", "rz")}, prescribed={0: {"uz": 1e-3}},
                                                springs={0: {"uz": 1e6}}), "prescribed and has a spring"),
    ("a spring on a zero prescribed component", dict(held={0: ("ux", "uy", "rx", "ry", "rz")},
                                                     prescribed={0: {"uz": 0.0}}, springs={0: {"uz": 1e6}}),
     "prescribed and has a spring"),
    ("a negative spring", dict(springs={1: {"uz": -1.0}}), ">= 0"),
    ("an unknown axes", dict(member_load_axes="member"), "member_load_axes"),
]


@pytest.mark.parametrize("case", REFUSED, ids=[c[0] for c in REFUSED])
def test_refusals(case):
    _, kw, words = case
    nodes, members = beam(2.0)
    kw = {"held": {0: "clamped"}, **kw}
    with pytest.raises(ValueError, match=words):
        solve_frame_3d(nodes, members, **kw)


def test_refusals_on_a_truss_bar():
    nodes = np.array([[0.0, 0, 0], [2.0, 0, 0]])
    bar = [Member(0, 1, section=SEC, youngs_modulus=E, kind="truss")]
    held = {0: ("ux", "uy", "uz"), 1: ("ux", "uy", "uz")}
    with pytest.raises(ValueError, match="truss bar takes no transverse load inside it"):
        solve_frame_3d(nodes, bar, held=held, point_forces={0: [(1.0, (0, 0, -1.0))]})
    with pytest.raises(ValueError, match="truss bar takes no moment inside it"):
        solve_frame_3d(nodes, bar, held=held, point_moments={0: [(1.0, (1.0, 0, 0))]})
    with pytest.raises(ValueError, match="only truss bars meet"):
        solve_frame_3d(nodes, bar, held=held, springs={1: {"rx": 1e3}})
    r = solve_frame_3d(nodes, bar, held=held, point_forces={0: [(0.5, (1e3, 0, 0))]})
    assert abs(r.reaction_force[0, 0] / -750.0 - 1) <= 1e-10


def test_of_equal_largest_stresses_the_first_is_reported():
    """A member whose normal stress is 1 at its start and 1 + 1 ulp at its end: equal to rounding. The larger of them
    was reported, so the position and section point of equal maxima (a symmetric beam's ends, 7.5e-16 apart on the
    Studio portal) followed the platform's last digit (x = L on macOS, x = 0 on Linux). The first stays now (before
    the change x = L was reported)."""
    import types
    from galerkin import frame3d
    length, one = 6.0, 1.0
    ulp = np.nextafter(one, 2.0) - one
    section = types.SimpleNamespace(section_points=np.array([[0.0, 0.0]]), second_moment_of_area=(1.0, 1.0),
                                    cross_section_area=1.0)
    polynomials = np.zeros((6, 3))
    polynomials[0] = [one, ulp / length, 0.0]                         # N = 1 + (ulp / L) x, the stress N / A
    stand_in = types.SimpleNamespace(sections=[section], _polynomials=[polynomials], position=[np.array([0.0, length])])
    cls = next(c for c in vars(frame3d).values() if isinstance(c, type) and hasattr(c, "largest_normal_stress"))
    value, x, point = cls.largest_normal_stress(stand_in, 0)
    assert one + ulp / length * length > one                          # the end is one ulp larger
    assert (value, x, point) == (one, 0.0, 0)
