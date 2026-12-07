# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""O2: view factors past a convex obstacle against Howell's closed forms (refsol.view_factors_2d).

Circles become inscribed regular N-gons (N = 16, 32, 64, 128) and the method's patch view factors
are grouped into the reference's surfaces (area-weighted rows, summed columns). The gates, fixed
before the results: on the finest polygons the largest difference of a grouped view factor at most
2e-3, its observed order between the two finest at least 1.8, and Richardson extrapolation of every
entry within 2e-4; for concentric cylinders F21 = P1/P2 within 1e-12. Cases: a cylinder inside
the concentric circle with an arc of the circle as one surface (arc angles pi/4 to 2 pi,
concentric_arc), a cylinder off the centre to four quarter arcs and a half arc
(eccentric_cylinder_arc), two parallel cylinders in the open (parallel_cylinders), and a cylinder
between two opposed strips with the rectangle's two open ends as surfaces
(strips_with_cylinder_enclosure).

Judged with refsol.view_factors_2d at commit a1932ca; until that module lands the file skips
(importorskip).
"""

import numpy as np
import pytest

from galerkin import _view_factors_2d as vf2d

howell = pytest.importorskip("refsol.view_factors_2d")

SIDES = (16, 32, 64, 128)


def ngon(centre, radius, n, phase=0.0):
    t = phase + 2 * np.pi * np.arange(n) / n
    return np.c_[centre[0] + radius * np.cos(t), centre[1] + radius * np.sin(t)]


def patches(loops):
    """Patches of loops given as (vertices CCW, faces_in): a wall faces into its polygon, a body out of it."""
    a, b, body, owner = [], [], [], []
    for k, (V, wall) in enumerate(loops):
        P = V if wall else V[::-1]
        a.append(P)
        b.append(np.roll(P, -1, axis=0))
        body.append(np.full(len(P), -1 if wall else k))
        owner.append(np.full(len(P), k))
    a, b = np.vstack(a), np.vstack(b)
    normal = np.c_[-(b - a)[:, 1], (b - a)[:, 0]]
    return a, b, normal / np.linalg.norm(normal, axis=1)[:, None], np.concatenate(body), np.concatenate(owner)


def grouped(F, a, b, groups):
    L = np.linalg.norm(b - a, axis=1)
    G = np.zeros((len(groups), len(groups)))
    for p, A in enumerate(groups):
        for q, B in enumerate(groups):
            G[p, q] = np.sum(L[A, None] * F[np.ix_(A, B)]) / np.sum(L[A])
    return G


def converge(values, exact):
    """(finest error, order, Richardson error) of grouped view factors on SIDES."""
    errors = np.array([np.max(np.abs(v - exact)) for v in values])
    order = np.log2(errors[-2] / errors[-1]) if errors[-1] > 0 else np.inf
    richardson = np.max(np.abs((4 * values[-1] - values[-2]) / 3 - exact))
    return errors, order, richardson


def gate(errors, order, richardson):
    assert errors[-1] <= 2e-3
    assert order >= 1.8
    assert richardson <= 2e-4


# --- a cylinder and an arc of the concentric circle -------------------------------------------------

R1, R2 = 0.03, 0.05


def concentric(n, beta):
    W, V = ngon((0, 0), R2, n), ngon((0, 0), R1, n)
    a, b, normal, body, owner = patches([(W, True), (V, False)])
    F = vf2d.view_factors(a, b, normal, body, (V, 1))
    k = int(round(beta / (2 * np.pi) * n))
    wall = np.flatnonzero(owner == 0)
    groups = [np.flatnonzero(owner == 1), wall[:k]] + ([wall[k:]] if k < n else [])
    return grouped(F, a, b, groups), F, a, b, owner


def test_o2_concentric_cylinders_f21_is_p1_over_p2():
    ref = howell.concentric_cylinders(radius=(R1, R2))
    for n in SIDES:
        G, F, a, b, owner = concentric(n, 2 * np.pi)
        L = np.linalg.norm(b - a, axis=1)
        P1, P2 = L[owner == 1].sum(), L[owner == 0].sum()
        assert abs(G[1, 0] - P1 / P2) <= 1e-12                      # rows: cylinder (inner), wall (outer)
        assert abs(G[0, 1] - 1) <= 1e-12
        # the inscribed polygons' perimeter ratio is r1/r2 exactly, so the closed form holds at every N
        assert np.max(np.abs(G - ref.view_factor)) <= 1e-12


@pytest.mark.parametrize("beta", [np.pi / 4, np.pi / 2, np.pi, 3 * np.pi / 2])
def test_o2_concentric_arc(beta):
    ref = howell.concentric_arc(radius=(R1, R2), arc_angle=beta)
    values = [concentric(n, beta)[0] for n in SIDES]
    gate(*converge(values, ref.view_factor))


# --- a cylinder off the centre to arcs of the circle ------------------------------------------------

RC, R, E = 0.02, 0.05, 0.015


def eccentric(n, arcs):
    W, V = ngon((0, 0), R, n), ngon((E, 0), RC, n)          # the cylinder's direction is angle 0
    a, b, normal, body, owner = patches([(W, True), (V, False)])
    F = vf2d.view_factors(a, b, normal, body, (V, 1))
    wall = np.flatnonzero(owner == 0)
    cyl = np.flatnonzero(owner == 1)
    out = []
    for start, end in arcs:
        arc = wall[int(round(start / (2 * np.pi) * n)):int(round(end / (2 * np.pi) * n))]
        out.append(grouped(F, a, b, [cyl, arc])[0, 1])
    return np.array(out)


def test_o2_eccentric_cylinder_to_arcs():
    arcs = [(0, np.pi / 2), (np.pi / 2, np.pi), (np.pi, 1.5 * np.pi), (1.5 * np.pi, 2 * np.pi), (0, np.pi)]
    exact = np.array([howell.eccentric_cylinder_arc(radius=(RC, R), offset=E, arc_angle=arc).view_factor[0]
                      for arc in arcs])
    values = [eccentric(n, arcs) for n in SIDES]
    gate(*converge(values, exact))


# --- two parallel cylinders in the open -------------------------------------------------------------

def test_o2_parallel_cylinders():
    r1, r2, gap = 0.01, 0.015, 0.01
    ref = howell.parallel_cylinders(radius=(r1, r2), gap=gap)
    values = []
    for n in SIDES:
        V1, V2 = ngon((0, 0), r1, n), ngon((r1 + r2 + gap, 0), r2, n, np.pi)
        a, b, normal, body, owner = patches([(V1, False), (V2, False)])
        F = vf2d.view_factors(a, b, normal, body, None)
        G = grouped(F, a, b, [np.flatnonzero(owner == 0), np.flatnonzero(owner == 1)])
        values.append(np.array([G[0, 1], G[1, 0]]))
    gate(*converge(values, ref.view_factor))


# --- a cylinder between two opposed strips: five surfaces -------------------------------------------

def test_o2_strips_with_cylinder_enclosure():
    w, h, rc, centre = 0.1, 0.06, 0.015, (0.01, 0.005)
    ref = howell.strips_with_cylinder_enclosure(length=w, separation=h, radius=rc, position=centre)
    names = list(ref.surfaces)
    values = []
    for n in SIDES:
        m = n // 4                                           # patches per side of the rectangle
        s = np.arange(m) / m
        corners = np.array([(-w / 2, -h / 2), (w / 2, -h / 2), (w / 2, h / 2), (-w / 2, h / 2)])
        W = np.vstack([corners[k] + np.outer(s, corners[(k + 1) % 4] - corners[k]) for k in range(4)])
        V = ngon(centre, rc, n)
        a, b, normal, body, owner = patches([(W, True), (V, False)])
        F = vf2d.view_factors(a, b, normal, body, (V, 1))
        side = {"bottom": np.arange(0, m), "opening_right": np.arange(m, 2 * m), "top": np.arange(2 * m, 3 * m),
                "opening_left": np.arange(3 * m, 4 * m), "cylinder": np.flatnonzero(owner == 1)}
        values.append(grouped(F, a, b, [side[name] for name in names]))
    gate(*converge(values, ref.view_factor))
