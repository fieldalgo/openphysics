# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A frame model of the piping system "BM3" of NUREG/CR-6645 (R. Morante and Y. Wang, Brookhaven, 1999, appendix A), written
for this test: straight pipes, elbows with the flexibility factor 1.65 / h, lumped masses, and springs to the ground. In inch,
lbf and lbf s^2/in; the frequencies of its first 14 modes and the reactions of appendix H are the published ones. The points
of its input spectrum (1 % damping, in g) are those of the Ansys verification case VM259 of the same system.
"""
import numpy as np
from scipy.linalg import eigh

YOUNGS_MODULUS, POISSON_RATIO, GRAVITY, ZERO_PERIOD = 2.9e7, 0.3, 386.4, 0.54
SECTIONS = {1: (3.5, 0.216), 2: (4.5, 0.237), 3: (8.625, 0.322)}           # outer diameter, wall
NODES = np.array([(0, 0, 0), (15, 0, 0), (19.5, -4.5, 0), (19.5, -180, 0), (19.5, -199.5, 0), (19.5, -204, 4.5), (19.5, -204,
    139.5), (24, -204, 144), (96, -204, 144), (254, -204, 144), (333, -204, 144), (411, -204, 144), (483, -204, 144), (487.5,
    -204, 148.5), (487.5, -204, 192), (487.5, -204, 235.5), (492, -204, 240), (575, -204, 240), (723, -204, 240), (727.5,
    -208.5, 240), (727.5, -264, 240), (727.5, -264, 205), (727.5, -264, 190), (733.5, -264, 184), (753.5, -264, 184), (845.5,
    -264, 184), (851.5, -264, 178), (851.5, -264, 160), (851.5, -264, 142), (851.5, -270, 136), (851.5, -360, 136), (727.5,
    -264, 255), (727.5, -264, 270), (727.5, -264, 306), (727.5, -264, 414), (739.5, -264, 426), (847.5, -264, 426), (955.5,
    -264, 426)], dtype=float)
#: elbow element: (the corner its ends' pipes meet at, its radius)
CORNERS = {2: ((19.5, 0, 0), 4.5), 5: ((19.5, -204, 0), 4.5), 7: ((19.5, -204, 144), 4.5), 13: ((487.5, -204, 144), 4.5), 16:
    ((487.5, -204, 240), 4.5), 19: ((727.5, -204, 240), 4.5), 23: ((727.5, -264, 184), 6.0), 26: ((851.5, -264, 184), 6.0), 29:
    ((851.5, -264, 136), 6.0), 35: ((727.5, -264, 426), 12.0)}
MASSES = np.array([0.017, 0.026, 0.212, 0.227, 0.031, 0.165, 0.165, 0.092, 0.267, 0.275, 0.182, 0.174, 0.092, 0.059, 0.101,
    0.059, 0.105, 0.268, 0.18, 0.073, 0.207, 0.088, 0.043, 0.052, 0.197, 0.178, 0.048, 0.063, 0.048, 0.175, 0.158, 0.163, 0.276,
    0.78, 0.687, 0.687, 1.17, 0.585])
#: (node, displacement or rotation 0 to 5) of each support, and its spring rate
SUPPORTS = [(1, 0), (1, 1), (1, 2), (1, 3), (1, 4), (1, 5), (4, 0), (4, 2), (7, 1), (11, 1), (11, 2), (15, 0), (17, 1), (17, 2),
    (36, 1), (36, 2), (38, 0), (38, 1), (38, 2), (38, 3), (38, 4), (38, 5), (23, 0), (23, 1), (31, 0), (31, 1), (31, 2), (31,
    3), (31, 4), (31, 5)]
RATES = [1e+11, 1e+11, 1e+11, 1e+20, 1e+20, 1e+20, 1e+08, 1e+08, 1e+08, 1e+08, 100000, 100000, 1e+08, 100000, 1e+08, 100000,
    1e+11, 1e+11, 1e+11, 1e+20, 1e+20, 1e+20, 100000, 1e+08, 1e+11, 1e+11, 1e+11, 1e+20, 1e+20, 1e+20]
SPECTRUM_FREQUENCY = [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2, 2.1, 2.2, 2.3,
    2.4, 2.5, 2.6, 2.7, 2.8, 2.9, 3, 3.15, 3.3, 3.45, 3.6, 3.8, 4, 4.2, 4.4, 4.6, 4.8, 5, 5.25, 5.5, 5.75, 6, 6.25, 6.5, 6.75,
    7, 7.25, 7.5, 7.75, 8, 8.5, 9, 9.5, 10, 10.5, 11, 11.5, 12, 12.5, 13, 13.5, 14, 14.5, 15, 16, 17, 18, 20, 22, 25, 28, 31,
    34]
SPECTRUM = [0.06, 0.13, 0.13, 0.2, 0.35, 0.39, 0.37, 0.41, 0.76, 0.64, 0.59, 0.91, 1.03, 1.46, 0.95, 0.91, 1.61, 1.92, 1.57,
    1.18, 2.65, 2.85, 3.26, 4.47, 4.75, 5.29, 7.44, 4.27, 4.61, 4.13, 3.96, 4.05, 2.44, 2.09, 2.29, 1.52, 1.34, 1.37, 1.36,
    1.31, 1.69, 1.27, 1.04, 0.76, 0.76, 0.69, 0.7, 0.74, 0.7, 0.67, 0.66, 0.61, 0.75, 0.6, 0.69, 0.61, 0.7, 0.59, 0.61, 0.56,
    0.59, 0.59, 0.59, 0.58, 0.59, 0.58, 0.55, 0.56, 0.55, 0.55, 0.55, 0.54, 0.54, 0.54, 0.54]
PUBLISHED_FREQUENCY = [2.9074, 4.3871, 5.5158, 5.7041, 6.9775, 7.3436, 7.8796, 10.302, 11.056, 11.233, 11.498, 12.431, 13.879,
    16.122]
#: the largest reactions with the Lindley-Yow coefficient, CQC and the missing mass
PUBLISHED_REACTION = [46.21, 3.58, 3.24, 112.68, 687.72, 229.08, 104.6, 33.36, 13.84, 15, 69.8, 586.1, 35.81, 63.26, 63.09,
    54.48, 768.9, 47.82, 38.32, 901.2, 2672.4, 3384, 343.3, 55.43, 56.71, 17.9, 22.35, 1636.8, 601.44, 1759.2]
MODES = 14


def _section(element):
    return 1 if element <= 20 else 2 if element <= 30 else 3


def _beam(a, b, section, flexibility=1.0):
    outer, wall = SECTIONS[section]
    inner, along = outer - 2 * wall, b - a
    area, inertia = np.pi / 4 * (outer ** 2 - inner ** 2), np.pi / 64 * (outer ** 4 - inner ** 4)
    length = np.linalg.norm(along)
    x = along / length
    y = np.cross(np.eye(3)[np.argmin(np.abs(x))], x)
    y /= np.linalg.norm(y)
    k = np.zeros((12, 12))
    twist = YOUNGS_MODULUS / 2 / (1 + POISSON_RATIO) * 2 * inertia
    for dof, stiffness in ((0, YOUNGS_MODULUS * area / length), (3, twist / length)):
        k[np.ix_([dof, dof + 6], [dof, dof + 6])] = stiffness * np.array([[1, -1], [-1, 1]])
    n = length
    bend = YOUNGS_MODULUS * inertia / flexibility / n ** 3 * np.array(
        [[12, 6 * n, -12, 6 * n], [6 * n, 4 * n * n, -6 * n, 2 * n * n], [-12, -6 * n, 12, -6 * n], [6 * n, 2 * n * n, -6 * n, 4 * n * n]])
    sign = np.diag([1, -1, 1, -1])
    k[np.ix_([1, 5, 7, 11], [1, 5, 7, 11])] += bend
    k[np.ix_([2, 4, 8, 10], [2, 4, 8, 10])] += sign @ bend @ sign
    turn = np.kron(np.eye(4), np.array([x, y, np.cross(x, y)]))
    return turn.T @ k @ turn


def _condense(k, keep, drop):
    return k[np.ix_(keep, keep)] - k[np.ix_(keep, drop)] @ np.linalg.solve(k[np.ix_(drop, drop)], k[np.ix_(drop, keep)])


def _elbow(a, b, corner, radius, section, pieces=24):
    outer, wall = SECTIONS[section]
    mean = (outer - wall) / 2
    flexibility = max(1.0, 1.65 / (wall * radius / mean ** 2))
    center = a + b - corner
    points = [center + (a - center) * np.cos(q) + (b - center) * np.sin(q) for q in np.linspace(0, np.pi / 2, pieces + 1)]
    size = 6 * (pieces + 1)
    k = np.zeros((size, size))
    for m in range(pieces):
        k[6 * m:6 * m + 12, 6 * m:6 * m + 12] += _beam(points[m], points[m + 1], section, flexibility)
    return _condense(k, np.r_[0:6, size - 6:size], np.arange(6, size - 6))


def solve():
    """``frequency`` (modes,) in Hz and, per g of spectral acceleration, the reactions (modes, 30) of every mode and the reactions
    (30,) of the whole mass moving with the base, for shaking along x."""
    size = 6 * len(NODES)
    k = np.zeros((size, size))
    ends = [(i, i + 1) for i in range(1, 31)] + [(21, 32)] + [(i, i + 1) for i in range(32, 38)]
    for element, (i, j) in enumerate(ends, 1):
        a, b = NODES[i - 1], NODES[j - 1]
        ix = np.r_[6 * (i - 1):6 * i, 6 * (j - 1):6 * j]
        k[np.ix_(ix, ix)] += (_elbow(a, b, np.array(CORNERS[element][0], float), CORNERS[element][1], _section(element))
                              if element in CORNERS else _beam(a, b, _section(element)))
    dof = np.array([6 * (node - 1) + c for node, c in SUPPORTS])
    rate = np.array(RATES)
    soft = rate <= 1e8                                                             # the others hold the pipe
    k[dof[soft], dof[soft]] += rate[soft]
    held = set(dof[~soft])
    free = [i for i in range(size) if i not in held]
    move, turn = (np.array([i for i in free if (i % 6 < 3) == kind]) for kind in (True, False))
    mass = np.repeat(MASSES, 6)
    values, shapes = eigh(_condense(k, move, turn), np.diag(mass[move]))
    along = (np.arange(size) % 6 == 0).astype(float)
    participation = shapes.T @ (mass[move] * along[move])

    def reaction(u):
        full = np.zeros(size)
        full[move] = u
        full[turn] = -np.linalg.solve(k[np.ix_(turn, turn)], k[np.ix_(turn, move)] @ u)
        force = (k @ full)[dof]
        force[soft] = -rate[soft] * full[dof[soft]]
        return force * GRAVITY

    modal = np.array([reaction(shapes[:, i] * participation[i] / values[i]) for i in range(len(values))])
    at_support = np.array([-GRAVITY * MASSES[node - 1] if c == 0 and r > 1e8 else 0.0 for (node, c), r in zip(SUPPORTS, rate)])
    return np.sqrt(values) / 2 / np.pi, modal, modal.sum(axis=0) + at_support
