# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes and bearings of the thin-film gates. Journals: R = 1 m, C = 1e-3 m, omega = 1 rad/s and mu = C^2, so that
pressures are in units of mu omega (R/C)^2 = 1 Pa."""
import math

import numpy as np

from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.thin_film import film_resultant, solve_liquid_film

C = 1e-3
MU = C**2


def grid(x, y):
    """Structured mesh on the given node lines, with the tags of rectangle_mesh."""
    base = rectangle_mesh(1.0, 1.0, len(x) - 1, len(y) - 1)
    i = np.rint(base.nodes[:, 0] * (len(x) - 1)).astype(int)
    j = np.rint(base.nodes[:, 1] * (len(y) - 1)).astype(int)
    return Mesh(np.column_stack([np.asarray(x)[i], np.asarray(y)[j]]), base.triangles, base.boundary, base.boundary_edges)


def journal_gap(eps, attitude=0.0):
    """h of a journal whose centre is displaced by eps C towards ``attitude`` (rad), smallest there."""
    return lambda p: C * (1 - eps * np.cos(p[:, 0] - attitude))


def load(mesh, result):
    """(int p cos theta, int p sin theta) over the film."""
    t = mesh.nodes[:, 0]
    return film_resultant(mesh, pressure=result.pressure, direction=np.column_stack([np.cos(t), np.sin(t)]))


def long_journal(eps, cells, cavitation, supply=0.0, width=0.02):
    """Start (and groove) at the largest gap, theta = -pi to pi with the smallest gap at 0; the sides are sealed."""
    mesh = grid(np.linspace(-math.pi, math.pi, cells + 1), [0.0, width])
    extra = {} if cavitation == "none" else {"cavitation_pressure": 0.0}
    r = solve_liquid_film(mesh, gap=journal_gap(eps), dynamic_viscosity=MU, wall_velocity={"lower": (1.0, 0.0)},
                          prescribed_pressure={"left": supply, "right": supply}, cavitation=cavitation, **extra)
    return mesh, r, load(mesh, r) / width


def grooved_bearing(ratio, x, y, *, rate=(0.0, 0.0), around=120, along=16):
    """The two-axial-groove bearing: journal centre at (x, y) C, x along the load, half the length L = 2 ratio R.

    Returns (F_x, F_y) of the film on the bearing and the outflow of both sides. The film of a pad starts at its groove, or at the
    largest gap where the groove lies in the widening film."""
    eps, attitude = math.hypot(x, y), math.atan2(y, x)
    half = ratio                                                                                       # L/2 = ratio R
    ys = half * np.sin(0.5 * math.pi * np.linspace(0, 1, along + 1))             # finer towards the open side at y = L/2
    force, side = np.zeros(2), 0.0
    for first, last in ((math.radians(-80), math.radians(80)), (math.radians(100), math.radians(260))):
        widest = attitude + math.pi
        if first < widest < last:
            first = widest
        mesh = grid(np.linspace(first, last, around + 1), ys)
        moving = None
        if rate != (0.0, 0.0):
            moving = lambda p: -C * (rate[0] * np.cos(p[:, 0]) + rate[1] * np.sin(p[:, 0]))
        r = solve_liquid_film(mesh, gap=journal_gap(eps, attitude), dynamic_viscosity=MU, wall_velocity={"lower": (1.0, 0.0)},
                              prescribed_pressure={"left": 0.0, "right": 0.0, "top": 0.0}, cavitation="reynolds", cavitation_pressure=0.0,
                              film_gap_rate=moving)
        force += 2 * load(mesh, r)
        side += 2 * r.outward_volumetric_flow_rate["top"]
    return force, side
