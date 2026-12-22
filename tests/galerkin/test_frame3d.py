# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d against closed forms, statics, an independent matrix solution and invariance.

Gates of the beams/frames pre-registration and its amendment 1 (ids S1-S9, F1-F3, B1-B3, C1). "rel" is
|a - b| / |b|; a vector is scaled by its largest reference magnitude. Every number here is SI.
"""
import math

import numpy as np
import pytest

from galerkin.frame3d import (Member, circle_section, general_section, i_section, rectangle_section,
                              solve_frame_3d, solve_frame_buckling_3d, solve_frame_modes_3d, tube_section)
from refsol.beams import cantilever_tip, frequencies, simply_supported_midspan
from refsol.buckling import euler_column, shear_column

E, NU, RHO, ALPHA = 210e9, 0.3, 7850.0, 12e-6
G = E / (2.0 * (1.0 + NU))


def rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.max(np.abs(a - b)) / np.max(np.abs(b)))


def line(n, length, direction=(1.0, 0.0, 0.0)):
    d = np.asarray(direction, float) / np.linalg.norm(direction)
    return np.outer(np.linspace(0.0, length, n + 1), d)


def beam(i, j, sec, orientation=(0.0, 1.0, 0.0), **kw):
    kw.setdefault("mass_density", RHO)
    kw.setdefault("linear_expansion_coefficient", ALPHA)
    return Member(i, j, section=sec, youngs_modulus=E, shear_modulus=G, orientation=orientation, **kw)


def chain(n, sec, **kw):
    return [beam(i, i + 1, sec, **kw) for i in range(n)]


RECT = rectangle_section(width=0.1, height=0.2, poisson_ratio=NU)


def _ref(sec, plane):
    """(I, kappa) for bending in the local x-y plane (Iz, κy) or x-z plane (Iy, κz)."""
    iy, iz = sec.second_moment_of_area
    ky, kz = sec.shear_correction_factor
    return (iz, ky) if plane == "y" else (iy, kz)


def _section_kw(sec, plane):
    i, k = _ref(sec, plane)
    return dict(youngs_modulus=E, shear_modulus=G, second_moment_of_area=i, cross_section_area=sec.cross_section_area,
                shear_correction_factor=k)


# ------------------------------------------------------------------------------------------- S1, S9

@pytest.mark.parametrize("n", [1, 7])
def test_s1_cantilever_with_shear_is_nodally_exact(n):
    length = 3 * 0.2                                       # L/h = 3: Φ ≈ 0.3
    p = 1e5
    x = line(n, length)
    r = solve_frame_3d(x, chain(n, RECT), held={0: "clamped"}, force={n: (0.0, p, -2 * p)})
    vy, ry = cantilever_tip(length=length, force=p, **_section_kw(RECT, "y"))
    vz, rz = cantilever_tip(length=length, force=-2 * p, **_section_kw(RECT, "z"))
    assert rel(r.displacement[n, 1], vy) <= 1e-12 and rel(r.rotation[n, 2], ry) <= 1e-12
    assert rel(r.displacement[n, 2], vz) <= 1e-12 and rel(r.rotation[n, 1], -rz) <= 1e-12   # w' = -ry
    phi = 12 * E * RECT.second_moment_of_area[0] / (RECT.shear_correction_factor[1] * G * RECT.cross_section_area
                                                   * length ** 2)
    assert 0.2 < phi < 0.4                                 # the x-z plane, depth h = 0.2 m


@pytest.mark.parametrize("n", [1, 10])
def test_s9_no_shear_locking_against_the_timoshenko_closed_form(n):
    """Post hoc companion of S9 (the registered S9 compares with Euler-Bernoulli; see the next test)."""
    length = 1000 * 0.2
    x = line(n, length)
    r = solve_frame_3d(x, chain(n, RECT), held={0: "clamped"}, force={n: (0.0, -1.0, 0.0)})
    vy, _ = cantilever_tip(length=length, force=-1.0, **_section_kw(RECT, "y"))
    assert rel(r.displacement[n, 1], vy) <= 1e-9


def s9_registered_relative_difference(n):
    length = 1000 * 0.2
    r = solve_frame_3d(line(n, length), chain(n, RECT), held={0: "clamped"}, force={n: (0.0, -1.0, 0.0)})
    iz = RECT.second_moment_of_area[1]
    return rel(r.displacement[n, 1], -length ** 3 / (3 * E * iz))


def test_s9_registered_against_euler_bernoulli_is_the_shear_term():
    """Registered S9 (rel <= 1e-9 against PL^3/(3EI) at L/h = 1000) is not met by a correct Timoshenko element:
    the shear term PL/(κGA) is E/(4κG) (h/L)^2 = 7.6e-7 of the bending term. This test pins that the difference is
    exactly that term (to 1e-5 of it; post hoc), which shows the element does not lock; the registered verdict is recorded as
    "registered, not met" in the study results."""
    iz = RECT.second_moment_of_area[1]
    kga = RECT.shear_correction_factor[0] * G * RECT.cross_section_area
    expected = (1000 * 0.2) / kga / ((1000 * 0.2) ** 3 / (3 * E * iz))
    for n in (1, 10):
        assert abs(s9_registered_relative_difference(n) - expected) <= 1e-5 * expected


# ---------------------------------------------------------------------------------------------- S2

@pytest.mark.parametrize("n", [2, 6])
def test_s2_simply_supported_uniform_load(n):
    length = 3 * 0.2
    q = -4e5
    x = line(n, length)
    held = {0: ("ux", "uy", "uz", "rx"), n: ("uy", "uz")}
    r = solve_frame_3d(x, chain(n, RECT), held=held, line_force_density={i: (0.0, q, 0.0) for i in range(n)},
                       stations=11)
    mid = simply_supported_midspan(length=length, line_force_density=q, **_section_kw(RECT, "y"))
    assert rel(r.displacement[n // 2, 1], mid) <= 1e-12
    s = r.position + np.arange(n)[:, None] * (length / n)
    m_ref = -q * s * (length - s) / 2.0                      # Mz > 0 sagging under a downward (q < 0) load
    v_ref = q * (length / 2.0 - s)                           # Vy on the +x̂ face: -(reaction + q s)
    assert float(np.max(np.abs(r.bending_moment[:, :, 1] - m_ref))) <= 1e-12 * abs(q) * length ** 2 / 8
    assert float(np.max(np.abs(r.shear_force[:, :, 0] - v_ref))) <= 1e-12 * abs(q) * length / 2


# ---------------------------------------------------------------------------------------------- S3

SECTIONS = {
    "circle": circle_section(radius=0.05, poisson_ratio=NU),
    "tube": tube_section(tube_outer_radius=0.05, tube_inner_radius=0.04, poisson_ratio=NU),
    "rectangle": RECT,
    "i": i_section(height=0.3, flange_width=0.15, flange_thickness=0.012, web_thickness=0.008, poisson_ratio=NU),
}


@pytest.mark.parametrize("name", sorted(SECTIONS))
def test_s3_axial_and_torsion(name):
    sec = SECTIONS[name]
    length, n = 2.0, 4
    r = solve_frame_3d(line(n, length), chain(n, sec), held={0: "clamped"}, force={n: (3e4, 0.0, 0.0)},
                       moment={n: (2e3, 0.0, 0.0)})
    assert rel(r.displacement[n, 0], 3e4 * length / (E * sec.cross_section_area)) <= 1e-12
    assert rel(r.rotation[n, 0], 2e3 * length / (G * sec.torsion_constant)) <= 1e-12


def test_s3_uniform_temperature_change():
    length, n, dt = 2.0, 4, 30.0
    free = solve_frame_3d(line(n, length), chain(n, RECT), held={0: "clamped"},
                          temperature_change={i: dt for i in range(n)})
    assert rel(free.displacement[n, 0], ALPHA * dt * length) <= 1e-12
    fixed = solve_frame_3d(line(n, length), chain(n, RECT), held={0: "clamped", n: "clamped"},
                           temperature_change={i: dt for i in range(n)})
    assert rel(fixed.normal_force, np.full_like(fixed.normal_force, -E * RECT.cross_section_area * ALPHA * dt)) <= 1e-12


@pytest.mark.parametrize("axis", ["y", "z"])
def test_s3_temperature_gradient_signs(axis):
    """Amendment 1: with gy = dT/dy only, tip uy = -α gy L^2/2 and rz = -α gy L; with gz only, tip uz = -α gz L^2/2
    and ry = +α gz L (the hotter side expands, so the beam bends away from it)."""
    length, n, g = 2.0, 4, 100.0
    grad = (g, 0.0) if axis == "y" else (0.0, g)
    r = solve_frame_3d(line(n, length), chain(n, RECT), held={0: "clamped"},
                       temperature_gradient={i: grad for i in range(n)})
    if axis == "y":
        assert rel(r.displacement[n, 1], -ALPHA * g * length ** 2 / 2) <= 1e-12
        assert rel(r.rotation[n, 2], -ALPHA * g * length) <= 1e-12
    else:
        assert rel(r.displacement[n, 2], -ALPHA * g * length ** 2 / 2) <= 1e-12
        assert rel(r.rotation[n, 1], ALPHA * g * length) <= 1e-12
    assert float(np.max(np.abs(r.bending_moment))) <= 1e-9 * E * RECT.second_moment_of_area[0] * ALPHA * g


# -------------------------------------------------------------------------------------- S4, S7 statics

def _left_side_moment(points, forces, cut):
    """Moment about ``cut`` that the cut-face force pair must cancel: minus the moments of the forces on the start
    side (r - cut) x F."""
    m = np.zeros(3)
    for r, f in zip(points, forces):
        m -= np.cross(np.asarray(r) - cut, f)
    return m


def three_hinged_portal(hload=2e4, vload=5e4, height=4.0, span=6.0):
    nodes = np.array([[0, 0, 0], [0, height, 0], [span / 2, height, 0], [span, height, 0], [span, 0, 0]], float)
    sec = i_section(height=0.3, flange_width=0.15, flange_thickness=0.012, web_thickness=0.008, poisson_ratio=NU)
    members = [beam(0, 1, sec, orientation=(-1, 0, 0)), beam(1, 2, sec, orientation=(0, 1, 0), released=(("rz", "end"),)),
               beam(2, 3, sec, orientation=(0, 1, 0)), beam(3, 4, sec, orientation=(1, 0, 0))]
    held = {0: ("ux", "uy", "uz", "rx", "ry"), 4: ("ux", "uy", "uz", "rx", "ry")}
    held.update({k: ("uz", "rx", "ry") for k in (1, 2, 3)})
    force = {1: (hload, 0.0, 0.0), 2: (0.0, -vload, 0.0)}
    return nodes, members, held, force


def test_s4_three_hinged_portal_against_statics():
    hload, vload, height, span = 2e4, 5e4, 4.0, 6.0
    nodes, members, held, force = three_hinged_portal(hload, vload, height, span)
    r = solve_frame_3d(nodes, members, held=held, force=force, stations=5)
    ey = (height * hload + vload * span / 2) / span
    ex = -span * ey / (2 * height)
    ax, ay = -hload - ex, vload - ey
    react = np.array([[ax, ay, 0.0], [ex, ey, 0.0]])
    assert rel(r.reaction_force[[0, 4]], react) <= 1e-12
    pts = [nodes[0], nodes[1], nodes[2], nodes[3]]
    f_on = [np.array([ax, ay, 0.0]), np.array([hload, 0.0, 0.0]), np.array([0.0, -vload, 0.0]), np.zeros(3)]
    worst = 0.0
    scale = abs(hload) * height + abs(vload) * span
    for i, mbr in enumerate(members):
        start = nodes[mbr.start]
        upstream = i + 1                                   # loads at nodes 0..i lie on the start side of member i
        for k, s in enumerate(r.position[i]):
            cut = start + r.frame[i][0] * s
            mg = _left_side_moment(pts[:upstream], f_on[:upstream], cut)
            ml = r.frame[i] @ mg
            got = np.array([r.torsional_moment[i, k], *r.bending_moment[i, k]])
            worst = max(worst, float(np.max(np.abs(got - ml))) / scale)
    assert worst <= 1e-12
    assert abs(r.bending_moment[1, -1, 1]) <= 1e-12 * scale          # the crown hinge carries no moment


def balance(nodes, r, members_q):
    """Force and moment (about the origin) imbalance of reactions, nodal loads and member line loads."""
    f = r.reaction_force.sum(0) + r.applied_force.sum(0)
    m = (np.cross(nodes, r.reaction_force) + r.reaction_moment + np.cross(nodes, r.applied_force)
         + r.applied_moment).sum(0)
    for (xi, xj, q) in members_q:
        length = np.linalg.norm(xj - xi)
        f = f + q * length
        m = m + np.cross((xi + xj) / 2, q * length)
    return f, m


# ---------------------------------------------------------------------------- S5, S6: a 3D frame

def space_frame(rotation=np.eye(3)):
    base = np.array([[0, 0, 0], [4, 0, 0], [4, 3, 0], [0, 3, 0], [0, 0, 3.5], [4, 0, 3.2], [4.5, 3, 3.4],
                     [0.2, 3, 3.6]], float)
    nodes = base @ rotation.T
    rect = rectangle_section(width=0.2, height=0.3, poisson_ratio=NU)
    tube = tube_section(tube_outer_radius=0.08, tube_inner_radius=0.065, poisson_ratio=NU)
    ibeam = i_section(height=0.3, flange_width=0.15, flange_thickness=0.012, web_thickness=0.008, poisson_ratio=NU)
    up = rotation @ np.array([0.0, 0.0, 1.0])
    side = rotation @ np.array([1.0, 0.3, 0.0])
    m = [beam(0, 4, rect, orientation=side), beam(1, 5, tube, orientation=side), beam(2, 6, ibeam, orientation=side),
         beam(3, 7, rect, orientation=rotation @ np.array([0.2, 1.0, 0.0])),
         beam(4, 5, ibeam, orientation=up), beam(5, 6, ibeam, orientation=up, released=(("ry", "end"), ("rz", "end"))),
         beam(6, 7, rect, orientation=up), beam(7, 4, tube, orientation=up, released=(("rx", "start"),)),
         beam(4, 6, tube, orientation=up),
         Member(0, 5, section=general_section(cross_section_area=8e-4, second_moment_of_area=(1e-8, 1e-8),
                                              torsion_constant=1e-8, shear_correction_factor=(1.0, 1.0)),
                youngs_modulus=E, linear_expansion_coefficient=ALPHA, mass_density=RHO, kind="truss")]
    held = {k: "clamped" for k in range(4)}
    force = {4: rotation @ np.array([2e4, -1e4, -3e4]), 6: rotation @ np.array([0.0, 1.5e4, -2e4])}
    moment = {7: rotation @ np.array([3e3, -2e3, 4e3])}
    q = {4: rotation @ np.array([0.0, 0.0, -6e3]), 6: rotation @ np.array([1e3, 0.0, -4e3])}
    dt = {8: 25.0, 9: -15.0}
    return nodes, m, held, force, moment, q, dt


def _independent_solution(nodes, members, held, force, moment, q, dt):
    """Dense direct stiffness solution from textbook element matrices (Przemieniecki's Timoshenko matrix, McGuire,
    Gallagher and Ziemian's transformation and static condensation of releases); no galerkin code."""
    n = len(nodes)
    size = 6 * n
    k_glob = np.zeros((size, size))
    f_glob = np.zeros(size)
    for a in range(n):
        f_glob[6 * a:6 * a + 3] += force.get(a, np.zeros(3))
        f_glob[6 * a + 3:6 * a + 6] += moment.get(a, np.zeros(3))
    for idx, mbr in enumerate(members):
        xi, xj = nodes[mbr.start], nodes[mbr.end]
        length = np.linalg.norm(xj - xi)
        ex = (xj - xi) / length
        sec = mbr.section
        a = sec.cross_section_area
        kl = np.zeros((12, 12))
        fl = np.zeros(12)
        kl[np.ix_([0, 6], [0, 6])] = E * a / length * np.array([[1, -1], [-1, 1]])
        if mbr.kind == "truss":
            ey = np.cross(ex, [0.0, 0.0, 1.0]) if abs(ex[2]) < 0.9 else np.cross(ex, [1.0, 0.0, 0.0])
            ey /= np.linalg.norm(ey)
        else:
            v = np.asarray(mbr.orientation, float)
            ey = v - (v @ ex) * ex
            ey /= np.linalg.norm(ey)
            iy, iz = sec.second_moment_of_area
            ky, kz = sec.shear_correction_factor
            kl[np.ix_([3, 9], [3, 9])] = G * sec.torsion_constant / length * np.array([[1, -1], [-1, 1]])
            py = 12 * E * iz / (ky * G * a * length ** 2)
            pz = 12 * E * iy / (kz * G * a * length ** 2)
            L = length
            cy = E * iz / ((1 + py) * L ** 3)
            kl[np.ix_([1, 5, 7, 11], [1, 5, 7, 11])] = cy * np.array(
                [[12, 6 * L, -12, 6 * L], [6 * L, (4 + py) * L ** 2, -6 * L, (2 - py) * L ** 2],
                 [-12, -6 * L, 12, -6 * L], [6 * L, (2 - py) * L ** 2, -6 * L, (4 + py) * L ** 2]])
            cz = E * iy / ((1 + pz) * L ** 3)
            kl[np.ix_([2, 4, 8, 10], [2, 4, 8, 10])] = cz * np.array(
                [[12, -6 * L, -12, -6 * L], [-6 * L, (4 + pz) * L ** 2, 6 * L, (2 - pz) * L ** 2],
                 [-12, 6 * L, 12, 6 * L], [-6 * L, (2 - pz) * L ** 2, 6 * L, (4 + pz) * L ** 2]])
        ez = np.cross(ex, ey)
        rot = np.stack([ex, ey, ez])
        if idx in q:
            ql = rot @ q[idx]
            L = length
            fl[[0, 6]] += ql[0] * L / 2
            fl[[1, 7]] += ql[1] * L / 2
            fl[[2, 8]] += ql[2] * L / 2
            if mbr.kind != "truss":
                fl[5] += ql[1] * L ** 2 / 12
                fl[11] -= ql[1] * L ** 2 / 12
                fl[4] -= ql[2] * L ** 2 / 12
                fl[10] += ql[2] * L ** 2 / 12
        if idx in dt:
            fl[[0, 6]] += E * a * ALPHA * dt[idx] * np.array([-1.0, 1.0])
        released = [{"ux": 0, "rx": 3, "ry": 4, "rz": 5}[c] + (6 if e == "end" else 0) for c, e in mbr.released]
        if mbr.kind == "truss":
            released = [3, 4, 5, 9, 10, 11]
        if released:
            r_ = np.array(released)
            keep = np.setdiff1d(np.arange(12), r_)
            krr = kl[np.ix_(r_, r_)]
            if mbr.kind == "truss":
                kl = kl.copy()
                kl[np.ix_(r_, r_)] = 0.0
                kl[np.ix_(r_, keep)] = 0.0
                kl[np.ix_(keep, r_)] = 0.0
            else:
                kar = kl[np.ix_(keep, r_)]
                k_new = np.zeros((12, 12))
                k_new[np.ix_(keep, keep)] = kl[np.ix_(keep, keep)] - kar @ np.linalg.solve(krr, kar.T)
                f_new = np.zeros(12)
                f_new[keep] = fl[keep] - kar @ np.linalg.solve(krr, fl[r_])
                kl, fl = k_new, f_new
        t = np.kron(np.eye(4), rot)
        gd = np.concatenate([np.arange(6 * mbr.start, 6 * mbr.start + 6), np.arange(6 * mbr.end, 6 * mbr.end + 6)])
        k_glob[np.ix_(gd, gd)] += t.T @ kl @ t
        f_glob[gd] += t.T @ fl
    fixed = np.zeros(size, bool)
    for a, comps in held.items():
        fixed[6 * a:6 * a + 6] = comps == "clamped"
    free = ~fixed
    u = np.zeros(size)
    u[free] = np.linalg.solve(k_glob[np.ix_(free, free)], f_glob[free])
    return u.reshape(n, 6)


def test_s5_space_frame_against_an_independent_matrix_solution():
    nodes, members, held, force, moment, q, dt = space_frame()
    r = solve_frame_3d(nodes, members, held=held, force=force, moment=moment, line_force_density=q,
                       temperature_change=dt)
    ref = _independent_solution(nodes, members, held, force, moment, q, dt)
    assert rel(r.displacement, ref[:, :3]) <= 1e-10
    assert rel(r.rotation, ref[:, 3:]) <= 1e-10


def test_s7_balance_of_forces_and_moments():
    nodes, members, held, force, moment, q, dt = space_frame()
    r = solve_frame_3d(nodes, members, held=held, force=force, moment=moment, line_force_density=q,
                       temperature_change=dt)
    f, m = balance(nodes, r, [(nodes[members[i].start], nodes[members[i].end], q[i]) for i in q])
    largest = max(float(np.max(np.abs(np.concatenate(list(force.values()))))), 6e3 * 5.0)
    assert float(np.max(np.abs(f))) <= 1e-9 * largest * 5.0
    assert float(np.max(np.abs(m))) <= 1e-9 * largest * 5.0
    portal = three_hinged_portal()
    rp = solve_frame_3d(portal[0], portal[1], held=portal[2], force=portal[3])
    fp, mp = balance(portal[0], rp, [])
    assert float(np.max(np.abs(fp))) <= 1e-9 * 5e4 * 6.0 and float(np.max(np.abs(mp))) <= 1e-9 * 5e4 * 6.0


def _rotations():
    rng = np.random.default_rng(20261222)
    out = []
    for _ in range(3):
        qm, _ = np.linalg.qr(rng.standard_normal((3, 3)))
        if np.linalg.det(qm) < 0:
            qm[:, 0] *= -1
        out.append(qm)
    return out


@pytest.mark.parametrize("k", range(3))
def test_s6_rotation_invariance(k):
    rot = _rotations()[k]
    base = space_frame()
    turned = space_frame(rot)
    kw = lambda f: dict(held=f[2], force=f[3], moment=f[4], line_force_density=f[5], temperature_change=f[6])
    r0 = solve_frame_3d(base[0], base[1], **kw(base))
    r1 = solve_frame_3d(turned[0], turned[1], **kw(turned))
    assert rel(r1.displacement, r0.displacement @ rot.T) <= 1e-11
    assert rel(r1.rotation, r0.rotation @ rot.T) <= 1e-11
    for name in ("normal_force", "shear_force", "torsional_moment", "bending_moment"):
        assert rel(getattr(r1, name), getattr(r0, name)) <= 1e-11, name
    f0 = solve_frame_modes_3d(base[0], base[1], held=base[2], mode_count=6).frequency
    f1 = solve_frame_modes_3d(turned[0], turned[1], held=turned[2], mode_count=6).frequency
    assert rel(f1, f0) <= 1e-11


# --------------------------------------------------------------------------------------------- S8

def test_s8_determinate_truss_by_the_method_of_joints():
    nodes = np.array([[0, 0, 0], [3, 0, 0], [1, 2.5, 0], [1.2, 0.9, 2.0]], float)
    bar = general_section(cross_section_area=1e-3, second_moment_of_area=(1e-7, 1e-7), torsion_constant=1e-7,
                          shear_correction_factor=(1.0, 1.0))
    pairs = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
    members = [Member(i, j, section=bar, youngs_modulus=E, kind="truss") for i, j in pairs]
    held = {0: ("ux", "uy", "uz"), 1: ("uy", "uz"), 2: ("uz",)}
    load = np.array([5e3, -8e3, -2e4])
    r = solve_frame_3d(nodes, members, held=held, force={3: load})
    # unknowns: 6 bar tensions and 6 reactions; 12 joint equations
    a = np.zeros((12, 12))
    b = np.zeros(12)
    for k, (i, j) in enumerate(pairs):
        e = (nodes[j] - nodes[i]) / np.linalg.norm(nodes[j] - nodes[i])
        a[3 * i:3 * i + 3, k] += e                  # tension pulls joint i toward j
        a[3 * j:3 * j + 3, k] -= e
    reac = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
    for k, (node, c) in enumerate(reac):
        a[3 * node + c, 6 + k] = 1.0
    b[9:12] = -load
    sol = np.linalg.solve(a, b)
    assert rel(r.normal_force[:, 0], sol[:6]) <= 1e-12
    assert rel(r.normal_force[:, -1], sol[:6]) <= 1e-12


# ------------------------------------------------------------------------------------- F1, F2, F3

def _bending_modes(n, length, kind):
    x = line(n, length)
    held = {i: ("ux", "uz", "rx", "ry") for i in range(n + 1)}
    if kind == "pinned-pinned":
        held[0] = ("ux", "uy", "uz", "rx", "ry")
        held[n] = ("ux", "uy", "uz", "rx", "ry")
    else:
        held[0] = "clamped"
    return solve_frame_modes_3d(x, chain(n, RECT), held=held, mode_count=3).frequency


@pytest.mark.parametrize("kind", ["pinned-pinned", "clamped-free"])
def test_f1_f2_timoshenko_frequencies_order_two_and_richardson(kind):
    length = 5 * 0.2
    method = "closed" if kind == "pinned-pinned" else "determinant"
    exact = frequencies(length=length, mass_density=RHO, kind=kind, mode_count=3, method=method,
                        **_section_kw(RECT, "y"))
    f64, f128 = _bending_modes(64, length, kind), _bending_modes(128, length, kind)
    order = np.log2(np.abs(f64 - exact) / np.abs(f128 - exact))
    assert np.all((order >= 1.9) & (order <= 2.1)), order
    richardson = (4 * f128 - f64) / 3
    assert float(np.max(np.abs(richardson / exact - 1))) <= 1e-5


@pytest.mark.parametrize("what", ["axial", "torsion"])
def test_f3_bar_modes_match_the_discrete_dispersion(what):
    length, n = 2.0, 32
    sec = RECT
    x = line(n, length)
    comp = {"axial": "ux", "torsion": "rx"}[what]
    others = tuple(c for c in ("ux", "uy", "uz", "rx", "ry", "rz") if c != comp)
    held = {i: others for i in range(n + 1)}
    held[0] = "clamped"
    f = solve_frame_modes_3d(x, chain(n, sec), held=held, mode_count=3).frequency
    c = math.sqrt(E / RHO) if what == "axial" else math.sqrt(G * sec.torsion_constant / (RHO * sec.polar_moment_of_area))
    h = length / n
    k = (2 * np.arange(1, 4) - 1) * math.pi / (2 * length)
    omega = c / h * np.sqrt(6 * (1 - np.cos(k * h)) / (2 + np.cos(k * h)))
    assert rel(2 * math.pi * f, omega) <= 1e-10
    f64 = solve_frame_modes_3d(line(64, length), chain(64, sec), held={**{i: others for i in range(65)}, 0: "clamped"},
                               mode_count=3).frequency
    f128 = solve_frame_modes_3d(line(128, length), chain(128, sec),
                                held={**{i: others for i in range(129)}, 0: "clamped"}, mode_count=3).frequency
    cont = c * k / (2 * math.pi)
    order = np.log2(np.abs(f64 - cont) / np.abs(f128 - cont))
    assert np.all((order >= 1.9) & (order <= 2.1)), order


# --------------------------------------------------------------------------------------- B1, B2, B3

END_HELD = {
    "pinned-pinned": (("uy", "uz", "rx"), ("ux", "uy", "uz")),
    "clamped-free": ("clamped", ()),
    "clamped-clamped": ("clamped", ("uy", "uz", "rx", "ry", "rz")),
    "clamped-pinned": ("clamped", ("uy", "uz")),
}


def _column(n, length, sec, kind):
    x = line(n, length)
    start, end = END_HELD[kind]
    held = {0: start}
    if end:
        held[n] = end
    if kind == "pinned-pinned":
        held = {0: ("ux", "uy", "uz", "rx"), n: ("uy", "uz")}
    r = solve_frame_buckling_3d(x, chain(n, sec), held=held, force={n: (-1.0, 0.0, 0.0)}, mode_count=1)
    return r


@pytest.mark.parametrize("kind", sorted(END_HELD))
def test_b1_euler_buckling_of_a_slender_column(kind):
    sec = rectangle_section(width=0.1, height=0.1, poisson_ratio=NU)
    length = 5000 * 0.1                                    # Φ = 12 E I/(κ G A L^2) = 1.2e-7 < 1e-6
    iy = sec.second_moment_of_area[0]
    euler = euler_column(youngs_modulus=E, second_moment_of_area=iy, length=length, kind=kind).critical_force
    r = _column(64, length, sec, kind)
    assert rel(r.load_factor[0], euler) <= 1e-6
    assert r.torsion_energy_fraction[0] <= 1e-3


@pytest.mark.parametrize("kind", sorted(END_HELD))
def test_b2_engesser_buckling_order_two_and_richardson(kind):
    sec = rectangle_section(width=0.1, height=0.1, poisson_ratio=NU)
    length = 5 * 0.1
    iy = sec.second_moment_of_area[0]
    ref = shear_column(youngs_modulus=E, shear_modulus=G, second_moment_of_area=iy,
                       cross_section_area=sec.cross_section_area, shear_correction_factor=sec.shear_correction_factor[1],
                       length=length, kind=kind, shear_model="engesser").critical_force
    p64, p128 = _column(64, length, sec, kind).load_factor[0], _column(128, length, sec, kind).load_factor[0]
    order = math.log2(abs(p64 - ref) / abs(p128 - ref))
    assert 1.9 <= order <= 2.1, order
    assert abs((4 * p128 - p64) / 3 / ref - 1) <= 1e-5


@pytest.mark.parametrize("n", [4, 32])
def test_b3_pure_torsional_buckling_is_exact(n):
    ibeam = i_section(height=0.3, flange_width=0.3, flange_thickness=0.006, web_thickness=0.005, poisson_ratio=NU)
    length = 1.0
    x = line(n, length)
    held = {0: "clamped", n: ("uy", "uz", "rx", "ry", "rz")}
    r = solve_frame_buckling_3d(x, chain(n, ibeam), held=held, force={n: (-1.0, 0.0, 0.0)}, mode_count=1)
    p_t = G * ibeam.torsion_constant * ibeam.cross_section_area / ibeam.polar_moment_of_area
    assert rel(r.load_factor[0], p_t) <= 1e-10
    assert r.torsion_energy_fraction[0] >= 0.999
    tube = tube_section(tube_outer_radius=0.05, tube_inner_radius=0.045, poisson_ratio=NU)
    rt = solve_frame_buckling_3d(x, chain(n, tube), held=held, force={n: (-1.0, 0.0, 0.0)}, mode_count=1)
    p_tube = G * tube.torsion_constant * tube.cross_section_area / tube.polar_moment_of_area
    assert rt.load_factor[0] < p_tube and rt.torsion_energy_fraction[0] <= 1e-3


# --------------------------------------------------------------------------------------------- C1

@pytest.mark.parametrize("ratio, beta", [(1, 0.141), (2, 0.229), (4, 0.281), (10, 0.312)])
def test_c1_rectangle_torsion_against_timoshenko_goodier(ratio, beta):
    sec = rectangle_section(width=0.01 * ratio, height=0.01, poisson_ratio=NU)
    got = sec.torsion_constant / (0.01 * ratio * 0.01 ** 3)
    assert round(got, 3) == beta


def test_c1_circle_and_tube_exact():
    c = circle_section(radius=0.05, poisson_ratio=NU)
    assert rel(c.torsion_constant, math.pi * 0.05 ** 4 / 2) <= 1e-14
    t = tube_section(tube_outer_radius=0.05, tube_inner_radius=0.04, poisson_ratio=NU)
    assert rel(t.torsion_constant, math.pi * (0.05 ** 4 - 0.04 ** 4) / 2) <= 1e-14
    assert rel(t.cross_section_area, math.pi * (0.05 ** 2 - 0.04 ** 2)) <= 1e-14


def test_b3_repeated_torsional_factor_does_not_hide_the_bending_load():
    """Post hoc (coordinator's note on amendment 1): the torsional factor of a uniformly compressed member is
    repeated once per free twist unknown (15 here), so the first 15 modes of this I column are torsional. The
    lowest bending load is found as mode 16 with the torsional term, labelled by torsion_energy_fraction, and as
    mode 1 with torsional_buckling=False; both give the same factor."""
    ibeam = i_section(height=0.3, flange_width=0.3, flange_thickness=0.006, web_thickness=0.005, poisson_ratio=NU)
    n = 16
    x = line(n, 1.0)
    held = {0: "clamped", n: ("uy", "uz", "rx", "ry", "rz")}
    load = {n: (-1.0, 0.0, 0.0)}
    with_t = solve_frame_buckling_3d(x, chain(n, ibeam), held=held, force=load, mode_count=n)
    p_t = G * ibeam.torsion_constant * ibeam.cross_section_area / ibeam.polar_moment_of_area
    assert rel(with_t.load_factor[:n - 1], np.full(n - 1, p_t)) <= 1e-10
    assert np.all(with_t.torsion_energy_fraction[:n - 1] >= 0.999)
    assert with_t.torsion_energy_fraction[n - 1] <= 1e-3
    without = solve_frame_buckling_3d(x, chain(n, ibeam), held=held, force=load, mode_count=1, torsional_buckling=False)
    assert without.torsion_energy_fraction[0] <= 1e-3
    assert rel(without.load_factor[0], with_t.load_factor[n - 1]) <= 1e-10
    # the lower of the two bending planes (here the strong axis: the web's small shear factor softens it)
    ref = min(shear_column(youngs_modulus=E, shear_modulus=G, second_moment_of_area=i,
                           cross_section_area=ibeam.cross_section_area, shear_correction_factor=k, length=1.0,
                           kind="clamped-clamped", shear_model="engesser").critical_force
              for i, k in zip(ibeam.second_moment_of_area, ibeam.shear_correction_factor[::-1]))
    assert rel(without.load_factor[0], ref) <= 1e-2          # 16 elements: an informative bound (1.5e-3 measured)
    with pytest.raises(ValueError, match="torsional_buckling"):
        solve_frame_buckling_3d(x, chain(n, ibeam), held=held, force=load, torsional_buckling=1)
