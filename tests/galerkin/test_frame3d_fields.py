# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d along the members: the station displacement and rotation fields, the exact largest normal
stress, and member_axes (gates D1-D4 and I4 of the simcase frame-kinds registration, amendment 1)."""

import sys
from pathlib import Path

import numpy as np
import pytest

from galerkin.frame3d import (Member, member_axes, rectangle_section, solve_frame_3d)
from galerkin.frame3d import _Model

sys.path.insert(0, str(Path(__file__).parent))
from test_frame3d import space_frame  # noqa: E402

E, NU = 210e9, 0.3
G = E / (2 * (1 + NU))


def rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-300))


def _beam(length, sec, n=1, **kw):
    nodes = np.array([[length * i / n, 0.0, 0.0] for i in range(n + 1)])
    members = [Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0), **kw)
               for i in range(n)]
    return nodes, members


PLANES = {"y": (1, 1, 0), "z": (2, 0, 1)}   # load component, Iy/Iz index, κ index


@pytest.mark.parametrize("plane", sorted(PLANES))
def test_d1_simply_supported_uniform_load_at_midspan(plane):
    comp, i_index, k_index = PLANES[plane]
    length, w = 2.0, 3e4
    sec = rectangle_section(width=0.1, height=0.3, poisson_ratio=NU)
    nodes, members = _beam(length, sec)
    q = np.zeros(3)
    q[comp] = -w
    r = solve_frame_3d(nodes, members, held={0: ("ux", "uy", "uz", "rx"), 1: ("uy", "uz")},
                       line_force_density={0: q}, stations=11)
    ei = E * sec.second_moment_of_area[i_index]
    kga = sec.shear_correction_factor[k_index] * G * sec.cross_section_area
    exact = 5 * w * length ** 4 / (384 * ei) + w * length ** 2 / (8 * kga)
    assert r.displacement[:, comp].max() == 0.0 == r.displacement[:, comp].min()   # nodes only: the silent zero
    assert abs(-r.station_displacement[0, 5, comp] / exact - 1) <= 1e-10


def test_d3_cantilever_uniform_load_at_every_station():
    length, w = 1.5, 2e4
    sec = rectangle_section(width=0.1, height=0.3, poisson_ratio=NU)
    nodes, members = _beam(length, sec)
    r = solve_frame_3d(nodes, members, held={0: "clamped"}, line_force_density={0: (0.0, 0.0, -w)}, stations=13)
    x = r.position[0]
    ei = E * sec.second_moment_of_area[0]
    kga = sec.shear_correction_factor[1] * G * sec.cross_section_area
    exact = w * (x ** 4 - 4 * length * x ** 3 + 6 * length ** 2 * x ** 2) / (24 * ei) + w * (2 * length * x - x ** 2) / (2 * kga)
    assert rel(-r.station_displacement[0, :, 2], exact) <= 1e-10
    slope = w * (x ** 3 - 3 * length * x ** 2 + 3 * length ** 2 * x) / (6 * ei)          # dw/dx of bending
    assert rel(r.station_rotation[0, :, 1], slope) <= 1e-10                              # ry = -θ, w downward


def test_d2_the_field_meets_the_end_values():
    nodes, members, held, force, moment, q, dt = space_frame()
    grad = {0: (30.0, -20.0), 6: (10.0, 5.0)}
    r = solve_frame_3d(nodes, members, held=held, force=force, moment=moment, line_force_density=q,
                       temperature_change=dt, temperature_gradient=grad)
    model = _Model(nodes, members, need_alpha=True)
    u = np.zeros(model.size)                       # the solve's unknowns, rebuilt from the nodal result
    for a in range(model.n):
        for c in range(6):
            if model.dof[a, c] >= 0:
                u[model.dof[a, c]] = (r.displacement if c < 3 else r.rotation)[a, c % 3]
    big, bigr = np.max(np.abs(r.displacement)), np.max(np.abs(r.rotation))
    for i, mbr in enumerate(members):
        for station, node in ((0, mbr.start), (-1, mbr.end)):
            assert np.max(np.abs(r.station_displacement[i, station] - r.displacement[node])) <= 1e-10 * big
            end = "start" if station == 0 else "end"
            if mbr.kind == "truss":
                assert not np.any(r.station_rotation[i])                       # a truss bar has no rotations
                continue
            local = r.frame[i] @ r.station_rotation[i, station]
            expect = r.frame[i] @ r.rotation[node]
            for k, comp in enumerate(("rx", "ry", "rz")):
                if (comp, end) not in mbr.released:
                    assert abs(local[k] - expect[k]) <= 1e-10 * bigr, (i, end, comp)
    # a released end: the field ends at the member's own unknown, not at the node
    released = members[5]
    assert ("rz", "end") in released.released
    assert abs((r.frame[5] @ r.station_rotation[5, -1])[2] - (r.frame[5] @ r.rotation[released.end])[2]) > 1e-6 * bigr


def test_d4_largest_normal_stress_between_stations():
    length, w, b, h = 2.0, 3e4, 0.1, 0.3
    sec = rectangle_section(width=b, height=h, poisson_ratio=NU)
    nodes, members = _beam(length, sec)
    r = solve_frame_3d(nodes, members, held={0: ("ux", "uy", "uz", "rx"), 1: ("uy", "uz")},
                       line_force_density={0: (0.0, 0.0, -w)}, stations=4)
    exact = (w * length ** 2 / 8) * (h / 2) / sec.second_moment_of_area[0]
    at_stations = np.max(np.abs(r.normal_stress(0)))
    assert at_stations < 0.95 * exact                                    # no station at midspan
    value, x, _ = r.largest_normal_stress(0)
    assert abs(abs(value) / exact - 1) <= 1e-12 and abs(x / (length / 2) - 1) <= 1e-12


def test_d4_off_centre_maximum_with_an_axial_force():
    """Simply supported beam, uniform load w, an end moment at B and an axial tension P: M(x) = M_B x/L +
    s w x (L - x)/2 has its vertex at x* = L/2 + M_B/(s w L) inside the span; σ_max = P/A + |M(x*)| (h/2)/Iy at a
    corner of the rectangle."""
    length, w, mb, p, b, h = 2.0, 1e4, 5e3, 5e4, 0.1, 0.3
    sec = rectangle_section(width=b, height=h, poisson_ratio=NU)
    nodes, members = _beam(length, sec)
    r = solve_frame_3d(nodes, members, held={0: ("ux", "uy", "uz", "rx"), 1: ("uy", "uz")},
                       line_force_density={0: (0.0, 0.0, -w)}, force={1: (p, 0.0, 0.0)},
                       moment={1: (0.0, -mb, 0.0)}, stations=3)
    m_end = r.bending_moment[0, -1, 0]
    m_mid = r.bending_moment[0, 1, 0]
    assert abs(r.bending_moment[0, 0, 0]) <= 1e-9 * abs(m_end) and abs(abs(m_end) / mb - 1) <= 1e-12
    sign = np.sign(m_mid - m_end / 2)                       # the sense of the parabola in the engine's My
    x_star = length / 2 + m_end / (sign * w * length)
    assert 0.1 * length < abs(x_star - length / 2) < 0.45 * length       # clearly off-centre, inside
    m_star = m_end * x_star / length + sign * w * x_star * (length - x_star) / 2
    exact = p / sec.cross_section_area + abs(m_star) * (h / 2) / sec.second_moment_of_area[0]
    value, at, _ = r.largest_normal_stress(0)
    assert abs(value / exact - 1) <= 1e-12 and abs(at / x_star - 1) <= 1e-12
    assert np.max(np.abs(r.normal_stress(0))) < value                         # the stations miss it


def test_i4_member_axes_equal_the_result_frame():
    nodes, members, held, force, moment, q, dt = space_frame()
    r = solve_frame_3d(nodes, members, held=held, force=force)
    axes = member_axes(nodes, members)
    assert axes.dtype == r.frame.dtype and np.array_equal(axes, r.frame)
    with pytest.raises(ValueError, match="parallel"):
        member_axes(nodes[:2] * 0 + np.array([[0, 0, 0], [1, 0, 0]]),
                    [Member(0, 1, section=members[0].section, youngs_modulus=E, shear_modulus=G,
                            orientation=(2, 0, 0))])
