# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Benchmark models of the geometrically nonlinear frame tests (tests/galerkin/test_frame3d_nonlinear*.py).

Each builder returns ``(nodes, members, held, loads)`` with loads a dict of the solve's ``force``/``moment``. Data
and sources are those of the gates in docs/packages/galerkin/frame3d.md ("Geometrically nonlinear statics").
"""
import math

import numpy as np

from galerkin.frame3d import Member, general_section

# ------------------------------------------------------------------------------------------- the circle (G3, G4)

CIRCLE = dict(length=10.0, ei=100.0, gj=100.0, ea=1e4, ga=5e3)


def circle_cantilever(n, rotation=None, offset=None):
    """Straight cantilever L = 10 along x, EI = GJ = 100, EA = 1e4, GA = 5e3 (κ = 1), clamped at node 0, the end
    moment 2πEI/L about z (λ = 1 rolls it into one full circle). ``rotation`` (3, 3) and ``offset`` (3,) place the
    whole model rigidly."""
    c = CIRCLE
    e, a = c["ea"], 1.0
    sec = general_section(cross_section_area=a, second_moment_of_area=(c["ei"] / e, c["ei"] / e),
                          torsion_constant=c["gj"] / c["ga"], shear_correction_factor=(1.0, 1.0))
    q = np.eye(3) if rotation is None else np.asarray(rotation, float)
    t = np.zeros(3) if offset is None else np.asarray(offset, float)
    nodes = np.c_[np.linspace(0.0, c["length"], n + 1), np.zeros((n + 1, 2))] @ q.T + t
    members = [Member(i, i + 1, section=sec, youngs_modulus=e, shear_modulus=c["ga"], orientation=tuple(q[:, 1]))
               for i in range(n)]
    moment = {n: tuple(q[:, 2] * 2.0 * math.pi * c["ei"] / c["length"])}
    return nodes, members, {0: "clamped"}, dict(moment=moment)


def circle_closed_form(n, psi):
    """The discrete closed form of registration §5: node k at R_n (sin kα, 1 − cos kα), rotation kα about z,
    α = ψ/n, R_n = l_n/(2 sin(α/2)), l_n = (L/n)(1 − α²/24). Returns (positions (n+1, 3), rotation angles)."""
    length = CIRCLE["length"]
    k = np.arange(n + 1)
    if psi == 0:
        return np.c_[k * length / n, np.zeros((n + 1, 2))], np.zeros(n + 1)
    alpha = psi / n
    chord = (length / n) * (1.0 - alpha ** 2 / 24.0)
    radius = chord / (2.0 * math.sin(alpha / 2.0))
    return np.c_[radius * np.sin(k * alpha), radius * (1.0 - np.cos(k * alpha)), np.zeros(n + 1)], k * alpha


# ------------------------------------------------------------------------------------------- the 45° bend (G7-G10, G15)

BEND = dict(radius=100.0, youngs_modulus=1e7, shear_modulus=5e6)
#: G8's torsion constant (amendment 2: J = 1/6 reproduces the reference digits) and the Saint-Venant value of S2
BEND_J = 1.0 / 6.0
BEND_J_SAINT_VENANT = 0.140577
#: tip positions (x, y, z) at P = 300 and 600: G8's reference (Surmont and Coache 2024, shooting; Bali et al. 2022,
#: FV) and amendment 2's rows for the Saint-Venant J
BEND_REFERENCE = {300.0: (22.24, 58.78, 40.19), 600.0: (15.68, 47.15, 53.47)}
BEND_REFERENCE_SAINT_VENANT = {300.0: (22.113, 58.536, 40.480), 600.0: (15.558, 46.892, 53.607)}


def bend(n, torsion_constant=BEND_J, scale=1.0, modulus_scale=1.0, rotation=None, offset=None):
    """Bathe and Bolourchi's 45° bend: arc of radius 100 in the x-y plane from the origin (tangent +y, centre
    (100, 0, 0)), unit square section (A = 1, I = 1/12, κ = 5/6), E = 1e7, G = E/2, clamped at the root, a dead tip
    force P in +z (reference load 1). ``scale`` multiplies every length and ``modulus_scale`` E and G; ``rotation``
    and ``offset`` place the model rigidly."""
    r = BEND["radius"] * scale
    phi = np.linspace(0.0, math.pi / 4.0, n + 1)
    q = np.eye(3) if rotation is None else np.asarray(rotation, float)
    t = np.zeros(3) if offset is None else np.asarray(offset, float)
    nodes = np.c_[r - r * np.cos(phi), r * np.sin(phi), np.zeros(n + 1)] @ q.T + t
    sec = general_section(cross_section_area=scale ** 2, second_moment_of_area=(scale ** 4 / 12.0, scale ** 4 / 12.0),
                          torsion_constant=torsion_constant * scale ** 4, shear_correction_factor=(5 / 6, 5 / 6))
    e = BEND["youngs_modulus"] * modulus_scale
    g = BEND["shear_modulus"] * modulus_scale
    members = [Member(i, i + 1, section=sec, youngs_modulus=e, shear_modulus=g, orientation=tuple(q[:, 2]))
               for i in range(n)]
    return nodes, members, {0: "clamped"}, dict(force={n: tuple(q[:, 2])})


# ------------------------------------------------------------------------------------------- von Mises truss (G11, G16)

TRUSS = dict(half_span=1.0, rise=0.1, ea=1.0)


def two_bar_truss():
    """Two corotational bars from (∓1, 0, 0) to the apex (0, 0.1, 0), EA = 1; supports pinned, the apex free in x
    and y (uz held); a downward dead load of 1 at the apex (node 2)."""
    a, h = TRUSS["half_span"], TRUSS["rise"]
    nodes = np.array([[-a, 0.0, 0.0], [a, 0.0, 0.0], [0.0, h, 0.0]])
    sec = general_section(cross_section_area=1.0, second_moment_of_area=(1.0, 1.0), torsion_constant=1.0,
                          shear_correction_factor=(1.0, 1.0))
    members = [Member(0, 2, section=sec, youngs_modulus=TRUSS["ea"], kind="truss"),
               Member(1, 2, section=sec, youngs_modulus=TRUSS["ea"], kind="truss")]
    return nodes, members, {0: "pinned", 1: "pinned", 2: ("uz",)}, dict(force={2: (0.0, -1.0, 0.0)})


def truss_load(w):
    """The closed form P(w) = 2 EA z (1/l − 1/L0), z = h − w, l = √(a² + z²): the downward apex load at the
    apex deflection w."""
    a, h, ea = TRUSS["half_span"], TRUSS["rise"], TRUSS["ea"]
    z = h - np.asarray(w, float)
    return 2.0 * ea * z * (1.0 / np.sqrt(a * a + z * z) - 1.0 / math.hypot(a, h))


TRUSS_LIMITS = ((3.8108719041808e-4, 0.0423607465169), (-3.8108719041808e-4, 0.1576392534831))


# ------------------------------------------------------------------------------------------- Lee's frame (G12, S3)

LEE = dict(length=120.0, area=6.0, inertia=2.0, youngs_modulus=720.0, poisson_ratio=0.3, load_offset=24.0)


def lee_frame(per_member):
    """Lee's frame: column (0, 0)-(0, 120) and beam (0, 120)-(120, 120) in the x-y plane, rigid knee, pinned at
    (0, 0) and (120, 120); A = 6, I = 2, E = 720, ν = 0.3, κ = 1; a downward dead load of 1 on the beam 24 from the
    knee. Out of plane held (uz, rx, ry at every node). Returns the model and the loaded node."""
    c = LEE
    n = per_member
    if (c["load_offset"] * n) % c["length"]:
        raise ValueError("the mesh must put a node at the load")
    col = np.c_[np.zeros(n + 1), np.linspace(0.0, c["length"], n + 1), np.zeros(n + 1)]
    beam = np.c_[np.linspace(0.0, c["length"], n + 1)[1:], np.full(n, c["length"]), np.zeros(n)]
    nodes = np.vstack([col, beam])
    e = c["youngs_modulus"]
    g = e / (2.0 * (1.0 + c["poisson_ratio"]))
    sec = general_section(cross_section_area=c["area"], second_moment_of_area=(c["inertia"], c["inertia"]),
                          torsion_constant=2.0 * c["inertia"], shear_correction_factor=(1.0, 1.0))
    members = [Member(i, i + 1, section=sec, youngs_modulus=e, shear_modulus=g, orientation=(0.0, 0.0, 1.0))
               for i in range(2 * n)]
    held = {i: ("uz", "rx", "ry") for i in range(len(nodes))}
    held[0] = ("ux", "uy", "uz", "rx", "ry")
    held[2 * n] = ("ux", "uy", "uz", "rx", "ry")
    load_node = n + int(round(c["load_offset"] * n / c["length"]))
    return nodes, members, held, dict(force={load_node: (0.0, -1.0, 0.0)}), load_node


# ------------------------------------------------------------------------------------------- Williams' toggle (G13, S5)

TOGGLE = dict(length=12.94, ea=1.885e6, ei=9.27e3, youngs_modulus=10.3e6, poisson_ratio=0.3)


def toggle(per_member, rise_angle):
    """Williams' toggle: two members of length 12.94 rising at ``rise_angle`` to the apex, rigidly joined there and
    clamped at the supports; EA = 1.885e6, EI = 9.27e3 (E = 10.3e6, A and I from them, ν = 0.3, κ = 5/6, J = 2I);
    a downward dead load of 1 at the apex; out of plane held. Returns the model, the apex node and the rise."""
    c = TOGGLE
    n = per_member
    half = c["length"] * math.cos(rise_angle)
    rise = c["length"] * math.sin(rise_angle)
    left = np.c_[np.linspace(-half, 0.0, n + 1), np.linspace(0.0, rise, n + 1), np.zeros(n + 1)]
    right = np.c_[np.linspace(0.0, half, n + 1)[1:], np.linspace(rise, 0.0, n + 1)[1:], np.zeros(n)]
    nodes = np.vstack([left, right])
    e = c["youngs_modulus"]
    g = e / (2.0 * (1.0 + c["poisson_ratio"]))
    a, i = c["ea"] / e, c["ei"] / e
    sec = general_section(cross_section_area=a, second_moment_of_area=(i, i), torsion_constant=2.0 * i,
                          shear_correction_factor=(5 / 6, 5 / 6))
    members = [Member(k, k + 1, section=sec, youngs_modulus=e, shear_modulus=g, orientation=(0.0, 0.0, 1.0))
               for k in range(2 * n)]
    held = {k: ("uz", "rx", "ry") for k in range(len(nodes))}
    held[0] = "clamped"
    held[2 * n] = "clamped"
    return nodes, members, held, dict(force={n: (0.0, -1.0, 0.0)}), n, rise


# ------------------------------------------------------------------------------------------- right-angle frame (S4)

def right_angle_frame(per_member, leg=240.0):
    """Argyris' right-angle frame of a 30 × 0.6 strip (E = 71240, ν = 0.31) in the x-y plane: leg 1 from the clamp
    (0, 0, 0) to the corner (0, leg, 0), leg 2 from the corner to the free end (leg, leg, 0). The strip's width lies
    in the plane (in-plane bending is about the strong axis) and its thickness along z. The reference load is a dead
    in-plane force of 1 at the free end along -y, normal to leg 2. Returns the model and the free-end node."""
    from galerkin.frame3d import rectangle_section
    n = per_member
    e, nu = 71240.0, 0.31
    sec = rectangle_section(width=0.6, height=30.0, poisson_ratio=nu)       # width along ŷ = z, height in plane
    leg1 = np.c_[np.zeros(n + 1), np.linspace(0.0, leg, n + 1), np.zeros(n + 1)]
    leg2 = np.c_[np.linspace(0.0, leg, n + 1)[1:], np.full(n, leg), np.zeros(n)]
    nodes = np.vstack([leg1, leg2])
    g = e / (2.0 * (1.0 + nu))
    members = [Member(k, k + 1, section=sec, youngs_modulus=e, shear_modulus=g, orientation=(0.0, 0.0, 1.0))
               for k in range(2 * n)]
    return nodes, members, {0: "clamped"}, dict(force={2 * n: (0.0, -1.0, 0.0)}), 2 * n


# ------------------------------------------------------------------------------------------- a space grid (sparse tangents)

def space_grid(bays, storeys, parts=4, load=1.0e6, lateral=1e-3):
    """A space frame of ``bays`` × ``bays`` bays (4 m along x, 4.6 m along y) and ``storeys`` storeys of 3.5 m: steel
    columns and beams of a 200 × 300 mm rectangle (E = 210 GPa, ν = 0.3), each member split in ``parts`` elements,
    clamped at the ground, a dead load of ``load`` N down at every top node with ``lateral`` of it along x. Returns
    the model and the free-unknown count."""
    from galerkin.frame3d import rectangle_section
    e, nu = 2.1e11, 0.3
    sec = rectangle_section(width=0.2, height=0.3, poisson_ratio=nu)
    g = e / (2.0 * (1.0 + nu))
    grid = {}
    nodes = []
    for k in range(storeys + 1):
        for i in range(bays + 1):
            for j in range(bays + 1):
                grid[i, j, k] = len(nodes)
                nodes.append((4.0 * i, 4.6 * j, 3.5 * k))
    members = []

    def member(a, b, orientation):
        start = grid[a]
        xa, xb = np.array(nodes[grid[a]]), np.array(nodes[grid[b]])
        for p in range(1, parts + 1):
            if p < parts:
                end = len(nodes)
                nodes.append(tuple(xa + (xb - xa) * p / parts))
            else:
                end = grid[b]
            members.append(Member(start, end, section=sec, youngs_modulus=e, shear_modulus=g,
                                  orientation=orientation))
            start = end

    for k in range(storeys + 1):
        for i in range(bays + 1):
            for j in range(bays + 1):
                if k < storeys:
                    member((i, j, k), (i, j, k + 1), (1.0, 0.0, 0.0))
                if k > 0 and i < bays:
                    member((i, j, k), (i + 1, j, k), (0.0, 0.0, 1.0))
                if k > 0 and j < bays:
                    member((i, j, k), (i, j + 1, k), (0.0, 0.0, 1.0))
    ground = [grid[i, j, 0] for i in range(bays + 1) for j in range(bays + 1)]
    top = [grid[i, j, storeys] for i in range(bays + 1) for j in range(bays + 1)]
    held = {a: "clamped" for a in ground}
    force = {a: (lateral * load, 0.0, -load) for a in top}
    return np.array(nodes), members, held, dict(force=force), 6 * (len(nodes) - len(ground))
