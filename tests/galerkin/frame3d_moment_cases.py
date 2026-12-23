# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases of the registered criteria for frame buckling by moments (test_frame3d_moment_buckling.py).

Narrow rectangles bend about their strong axis (local y here, width across it along local y) and buckle sideways: E I of
the weak axis, G J. Shear is made stiff (κ = 1e6) where a closed form of a shear-rigid beam is the reference."""
import math

import numpy as np
from galerkin.frame3d import Member, circle_section, general_section, rectangle_section, solve_frame_buckling_3d

E, G = 2e11, 8e10
STIFF = (1e6, 1e6)


def narrow(b=0.01, h=0.1):
    """(section, E I weak, G J, A, Ip): b across (local y), h along local z."""
    a, strong, weak, j = b*h, b*h**3/12, h*b**3/12, h*b**3/3*(1 - 0.63*b/h)
    return general_section(cross_section_area=a, second_moment_of_area=(strong, weak), torsion_constant=j,
                           shear_correction_factor=STIFF), E*weak, G*j, a, strong + weak


def straight(length, parts, section, axis=(1.0, 0, 0), side=(0, 1.0, 0), modulus=E, shear=G):
    nodes = np.outer(np.linspace(0, length, parts + 1), axis)
    return nodes, [Member(k, k + 1, section=section, youngs_modulus=modulus, shear_modulus=shear, orientation=side)
                   for k in range(parts)]


def first(model, held, **loads):
    return float(solve_frame_buckling_3d(*model, held=held, **loads).load_factor[0])


def richardson(coarse, fine, order=2):
    return fine + (fine - coarse)/(2**order - 1)


SIMPLE = lambda n: {0: ("ux", "uy", "uz", "rx"), n: ("uy", "uz", "rx")}                          # noqa: E731


def end_moments(parts, length=3.0, compression=0.0):
    """Factor of a unit moment about the strong axis at both ends, with an axial force."""
    section, *_ = narrow()
    return straight(length, parts, section), SIMPLE(parts), {
        "moment": {0: (0, 1.0, 0), parts: (0, -1.0, 0)}, "force": {parts: (-compression, 0, 0)}}


def tip_force(parts, length=3.0):
    return straight(length, parts, narrow()[0]), {0: "clamped"}, {"force": {parts: (0, 0, 1.0)}}


def middle_force(parts, length=3.0):
    return straight(length, parts, narrow()[0]), SIMPLE(parts), {"force": {parts//2: (0, 0, -1.0)}}


# -- right-angle frames of the 30 x 0.6 mm strip, legs of 240 mm --------------------------------------------------

STRIP_E, STRIP_NU, LEG = 71240e6, 0.31, 0.24


def strip_section(shear=None):
    """The strip with J = b h^3/3, as the published values take it, or galerkin's own rectangle."""
    if shear is None:
        return rectangle_section(width=0.030, height=0.0006, poisson_ratio=STRIP_NU)
    b, h = 0.030, 0.0006
    return general_section(cross_section_area=b*h, second_moment_of_area=(b*h**3/12, h*b**3/12),
                           torsion_constant=b*h**3/3, shear_correction_factor=shear)


def right_angle(parts, corner, ends, section):
    nodes = [ends[0] + (corner - ends[0])*k/parts for k in range(parts + 1)] \
        + [corner + (ends[1] - corner)*k/parts for k in range(1, parts + 1)]
    toward = corner - 0.5*(ends[0] + ends[1])
    return np.array(nodes), [Member(k, k + 1, section=section, youngs_modulus=STRIP_E,
                                    shear_modulus=STRIP_E/2/(1 + STRIP_NU), orientation=tuple(toward))
                             for k in range(2*parts)]


def argyris(parts, sign):
    """Ends on x, corner above: both ends free to turn about z, one to slide along x; opposite moments about z."""
    half = LEG/math.sqrt(2)
    model = right_angle(parts, np.array([0, half, 0]), (np.array([-half, 0, 0.0]), np.array([half, 0, 0.0])),
                        strip_section(STIFF))
    held = {0: ("ux", "uy", "uz", "rx", "ry"), 2*parts: ("uy", "uz", "rx", "ry")}
    return model, held, {"moment": {0: (0, 0, sign*1e-3), 2*parts: (0, 0, -sign*1e-3)}}          # N m: factor in N mm


def ssll105(parts, sign):
    """Foot at the origin, leg along x, arm down; force on the tip along x."""
    model = right_angle(parts, np.array([LEG, 0, 0]), (np.zeros(3), np.array([LEG, -LEG, 0.0])),
                        strip_section())
    return model, {0: "clamped"}, {"force": {2*parts: (sign, 0, 0)}}


def shaft(parts, length=2.0):
    """A round shaft under a semitangential end torque, v = w = 0 at both ends, their rotations free."""
    section = circle_section(radius=0.01, poisson_ratio=0.25)
    section = general_section(cross_section_area=section.cross_section_area,
                              second_moment_of_area=section.second_moment_of_area,
                              torsion_constant=section.torsion_constant, shear_correction_factor=STIFF)
    return straight(length, parts, section), {0: ("ux", "uy", "uz", "rx"), parts: ("uy", "uz")}, {
        "moment": {parts: (1.0, 0, 0)}}
