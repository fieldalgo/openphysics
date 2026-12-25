# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The load at which a stack of plies buckles in waves as short as its own thickness and shorter: stiff skins that wrinkle on a soft
core (package-private).

Plate theory has no such wave, so its buckling loads can lie above the load a sandwich carries, and its static answers say nothing. The
closed form for one skin on a deep core is c (E_f E_c G_c)^(1/3), c 0.91 by theory and 0.5 in design (Hoff and Mautner 1945). Here the
problem it stands for is solved for any stack: an infinite plate in 3D elasticity, displacements that vary as a wave along one
direction and freely over the thickness (line elements of the fourth order), and the plies' in-plane stresses as they are in the
plate's answer. The lowest factor on those stresses over the wave length and the direction is the answer.

An orthotropic ply does not give its modulus across the thickness. ``modulus_across`` takes the one that goes with the smaller of its two
transverse shear moduli in an isotropic material, 2 (1 + nu12) min(G13, G23)."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.linalg as sl

from . import _laminate_common

ORDER = 4
#: the longest wave over the thickness of the stack, and the shortest over the thinnest of the outer and the stiff plies; stiff is a
#: modulus above this part of the largest
LONGEST, SHORTEST, STIFF = 4.0, 4.0, 0.1
#: a stack whose largest compressive ply stress is below this part of 0.5 (E_f E_c G_c)^(1/3) is not looked at
GATE = 0.2
#: first looked at, with wave lengths at most ``RATIO`` apart; halved intervals follow around the lowest
DIRECTIONS, WAVES, RATIO, HALVINGS = 6, 8, 1.8, 5


@dataclass(frozen=True)
class Wrinkling:
    """``factor``: on the stresses given; ``wave_length`` in m; ``assumed``: E3 in Pa of the softest orthotropic ply, None when every
    ply is isotropic."""
    factor: float
    wave_length: float
    assumed: float | None


def modulus_across(ply) -> float:
    e1, _, nu12, _, g13, g23, *_ = _laminate_common.constants(ply)
    return e1 if not hasattr(ply, "shear_modulus") else 2.0 * (1.0 + min(nu12, 0.45)) * min(g13, g23)


def _stiffness(ply):
    """(6, 6) in the ply's axes, the order xx, yy, zz, yz, xz, xy."""
    e1, e2, nu12, g12, g13, g23, *_ = _laminate_common.constants(ply)
    e3, across = modulus_across(ply), min(abs(nu12), 0.45)
    compliance = np.array([[1.0 / e1, -nu12 / e1, -across / max(e1, e3)], [-nu12 / e1, 1.0 / e2, -across / max(e2, e3)],
                           [-across / max(e1, e3), -across / max(e2, e3), 1.0 / e3]])
    if hasattr(ply, "shear_modulus") is False:
        compliance = (np.eye(3) * (1.0 + nu12) - nu12) / e1
    out = np.diag([0.0, 0.0, 0.0, g23, g13, g12])
    out[:3, :3] = np.linalg.inv(compliance)
    return out


def _turned(stiffness, angle):
    """The stiffness in axes from which the ply's are turned by ``angle`` about z."""
    c, s = np.cos(angle), np.sin(angle)
    strain = np.array([[c * c, s * s, 0, 0, 0, c * s], [s * s, c * c, 0, 0, 0, -c * s], [0, 0, 1, 0, 0, 0],
                       [0, 0, 0, c, -s, 0], [0, 0, 0, s, c, 0], [-2 * c * s, 2 * c * s, 0, 0, 0, c * c - s * s]])
    return strain.T @ stiffness @ strain


def _line(thicknesses):
    """The nodes' heights from the bottom, and of every element its ply, its nodes and its height; thick plies are cut finer towards
    their thinner neighbours, where short waves die out."""
    cuts, owner, z = [0.0], [], 0.0
    for i, t in enumerate(thicknesses):
        near = min([t] + [thicknesses[j] for j in (i - 1, i + 1) if 0 <= j < len(thicknesses)])
        sizes, left = [], 0.5 * t
        step = max(near, t / 200.0)
        while left > 1.5 * step:
            sizes.append(step)
            left -= step
            step *= 2.5
        sizes.append(left)
        for size in ([t] if len(sizes) == 1 else sizes + sizes[::-1]):
            z += size
            cuts.append(z)
            owner.append(i)
    return np.array(cuts), np.array(owner)


def _basis():
    """Gauss points and weights on (0, 1), and the nodal basis of an element with its derivative at them."""
    nodes = 0.5 * (1.0 - np.cos(np.pi * np.arange(ORDER + 1) / ORDER))
    x, w = np.polynomial.legendre.leggauss(ORDER + 2)
    x, w = 0.5 * (1.0 + x), 0.5 * w
    powers = np.arange(ORDER + 1)
    inverse = np.linalg.inv(nodes[:, None] ** powers)
    slope = np.where(powers > 0, powers * x[:, None] ** np.maximum(powers - 1, 0), 0.0)
    return x, w, (x[:, None] ** powers) @ inverse, slope @ inverse


def _matrices(line, stiffness, compression):
    """K0, K1, K2 with K = K0 + k K1 + k^2 K2 for the wave number k, and G with k^2 G the work of the compression. The unknowns are u
    and v along and across the wave, a quarter wave ahead of the deflection w."""
    cuts, owner = line
    x, w, value, slope = _basis()
    n = ORDER * len(owner) + 1
    k0, k1, k2, g = (np.zeros((3 * n, 3 * n)) for _ in range(4))
    for e, ply in enumerate(owner):
        h, c = cuts[e + 1] - cuts[e], stiffness[ply]
        mass, stiff, mixed = (value.T * w) @ value * h, (slope.T * w) @ slope / h, (value.T * w) @ slope
        at = np.arange(ORDER * e, ORDER * e + ORDER + 1)
        u, v, d = (np.ix_(at + i * n, at + j * n) for i, j in ((0, 0), (1, 1), (2, 2)))
        uv, uw, vw = (np.ix_(at + i * n, at + j * n) for i, j in ((0, 1), (0, 2), (1, 2)))
        k2[u] += c[0, 0] * mass
        k2[v] += c[5, 5] * mass
        k2[uv] += c[0, 5] * mass
        k2[d] += c[4, 4] * mass
        k0[u] += c[4, 4] * stiff
        k0[v] += c[3, 3] * stiff
        k0[uv] += c[3, 4] * stiff
        k0[d] += c[2, 2] * stiff
        k1[uw] += c[4, 4] * mixed.T - c[0, 2] * mixed
        k1[vw] += c[3, 4] * mixed.T - c[2, 5] * mixed
        load = (value.T * (w * compression(ply, cuts[e] + h * x))) @ value * h
        for block in (u, v, d):
            g[block] += load
    for m in (k0, k1, k2):
        m[n:2 * n, :n] = m[:n, n:2 * n].T
        m[2 * n:, :2 * n] = m[:2 * n, 2 * n:].T
    return k0, k1, k2, g


def _lowest_stress(layers, strain, curvature, temperature):
    """(T,) the smallest principal in-plane stress on the faces of the plies, for strains and curvatures (T, 3)."""
    out, z = np.full(len(strain), np.inf), -0.5 * sum(float(p.thickness) for p in layers)
    for ply in layers:
        q, _, alpha = _laminate_common.ply_matrices(ply)
        for at in (z, z + float(ply.thickness)):
            x, y, xy = ((strain - at * curvature - alpha * (temperature[0] + temperature[1] * at)) @ q).T
            out = np.minimum(out, 0.5 * (x + y) - np.hypot(0.5 * (x - y), xy))
        z += float(ply.thickness)
    return out


def wrinkling(layers, strain, curvature, temperature=(0.0, 0.0), below=np.inf) -> Wrinkling | None:
    """The lowest ``Wrinkling`` of a stack whose plies are strained by ``strain`` - z ``curvature`` ([xx, yy, engineering xy], z from the
    middle, in the axes of the plies' rotations) and warmed by temperature[0] + temperature[1] z. None when nothing is compressed enough
    to look, or when the first look finds nothing near ``below``, a factor already found elsewhere."""
    thicknesses = np.array([float(p.thickness) for p in layers])
    height, strain, curvature = thicknesses.sum(), np.asarray(strain, dtype=float), np.asarray(curvature, dtype=float)
    plane = [_laminate_common.ply_matrices(p)[0] for p in layers]
    expansion = [_laminate_common.ply_matrices(p)[2] for p in layers]
    # the strain that makes the stress of a ply is even[ply] - z uneven[ply]
    even, uneven = ([a - alpha * t for alpha in expansion] for a, t in ((strain, temperature[0]), (curvature, -temperature[1])))
    lowest = float(_lowest_stress(layers, strain[None], curvature[None], temperature)[0])
    soft = min(modulus_across(p) for p in layers), min(min(_laminate_common.constants(p)[4:6]) for p in layers)
    moduli = np.array([max(_laminate_common.constants(p)[:2]) for p in layers])
    hard = moduli.max()
    if not -lowest > GATE * 0.5 * (hard * soft[0] * soft[1]) ** (1.0 / 3.0):
        return None
    line = _line(thicknesses)
    solid, turns = [_stiffness(p) for p in layers], [_laminate_common.constants(p)[8] for p in layers]
    shortest = SHORTEST * min(thicknesses[0], thicknesses[-1], thicknesses[moduli > STIFF * hard].min())
    longest = max(LONGEST * height, 2.0 * shortest)
    waves = max(WAVES, 1 + int(np.ceil(np.log(longest / shortest) / np.log(RATIO))))

    def along(angle):
        """The factor as a function of the wave length, for waves along ``angle``."""
        c, s = np.cos(angle), np.sin(angle)
        n = np.array([c * c, s * s, 2.0 * c * s])

        def compression(ply, z):
            z = z - 0.5 * height
            return -(n @ plane[ply]) @ (even[ply][:, None] - z * uneven[ply][:, None])

        k0, k1, k2, g = _matrices(line, [_turned(m, t - angle) for m, t in zip(solid, turns)], compression)

        def factor(length):
            k = 2.0 * np.pi / length
            try:
                largest = sl.eigh(k * k * g, k0 + k * k1 + k * k * k2, eigvals_only=True,
                                  subset_by_index=[len(g) - 1, len(g) - 1], check_finite=False)[0]
            except np.linalg.LinAlgError:
                return np.inf
            return 1.0 / largest if largest > 0.0 else np.inf
        return factor

    angles, lengths = np.pi * np.arange(DIRECTIONS) / DIRECTIONS, np.geomspace(shortest, longest, waves)
    table = np.array([[f(x) for x in lengths] for f in map(along, angles)])
    if not table.min() < 1.2 * below:
        return None

    def descend(i, j):
        """``(factor, wave length)`` at the bottom of the valley with the point i, j of the table."""
        best, angle, length, step, ratio = table[i, j], angles[i], lengths[j], np.pi / DIRECTIONS, lengths[1] / lengths[0]
        for _ in range(HALVINGS):
            step, ratio = 0.5 * step, np.sqrt(ratio)
            for a in (angle - step, angle, angle + step):
                f = along(a)
                for x in (length / ratio, length * ratio) if a == angle else (length / ratio, length, length * ratio):
                    x = min(max(x, shortest), longest)
                    found = f(x)
                    if found < best:
                        best, angle, length = found, a, x
        return best, length

    first = np.unravel_index(np.argmin(table), table.shape)
    apart = np.abs(np.arange(DIRECTIONS)[:, None] - first[0])
    apart = np.maximum(np.minimum(apart, DIRECTIONS - apart), np.abs(np.arange(waves) - first[1]))
    second = np.unravel_index(np.argmin(np.where(apart > 1, table, np.inf)), table.shape)
    best, length = min(descend(*at) for at in ((first, second) if table[second] < 1.2 * table[first] else (first,)))
    guessed = [modulus_across(p) for p in layers if hasattr(p, "shear_modulus")]
    return Wrinkling(float(best), float(length), min(guessed) if guessed else None)


#: how many places of a plate are looked at, and how far apart they are, over its extent
PLACES, APART = 5, 0.1
#: a place whose largest compression is below this part of the plate's largest is not looked at
ENOUGH = 0.6


def face_wrinkling(mesh, result, inputs, load_factor=1.0) -> Wrinkling | None:
    """The lowest ``Wrinkling`` of a finished static or buckling solve of a laminated plate or shell, its factor on the loads of a static
    one and on ``load_factor`` times the in-plane force of a buckling one. Looked at where the plies are compressed most."""
    layers = inputs["layers"]
    if _laminate_common.uniform(layers):
        return None
    corners = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.triangles)]
    if hasattr(result, "strain_energy"):
        strain, curvature = np.array(result.strain, dtype=float), np.array(result.curvature, dtype=float)
        strain[:, 2] *= 2.0
        curvature[:, 2] *= 2.0
    else:
        force = load_factor * np.asarray(result.membrane_force_per_width, dtype=float)
    temperature = tuple(float(inputs.get(name) or 0.0) for name in ("temperature_change", "temperature_gradient"))
    turn = np.broadcast_to(np.eye(3), (len(corners), 3, 3))
    if "material_axis" in inputs:                                   # strains of a facet's frame, turned to the plies' axes
        c, s = _laminate_common.material_rotation(np.asarray(result.frame), inputs["material_axis"])
        turn = np.moveaxis(np.array([[c * c, s * s, c * s], [s * s, c * c, -c * s], [-2 * c * s, 2 * c * s, c * c - s * s]]), 2, 0)
    if hasattr(result, "strain_energy"):
        strain, curvature = (np.einsum("tab,tb->ta", turn, v) for v in (strain, curvature))
    else:                                                           # forces turn as stresses do; the stack is flat before it buckles
        back = np.linalg.inv(turn)
        force = np.einsum("tba,tb->ta", back, force)
        strain = np.linalg.solve(_laminate_common.section(layers, 1.0)[0], force.T).T
        curvature = np.zeros_like(strain)
    middle, lowest = corners.mean(axis=1), _lowest_stress(layers, strain, curvature, temperature)
    apart, found = APART * float(np.max(np.ptp(middle, axis=0))), []
    if not hasattr(result, "strain_energy") and np.ptp(strain, axis=0).max() <= 1e-9 * np.abs(strain).max():
        lowest[1:] = np.inf                                         # a uniform force: one place stands for all
    most, factor = float(lowest.min(initial=0.0)), np.inf
    for _ in range(PLACES):
        t = int(np.argmin(lowest))
        if not lowest[t] < min(0.0, ENOUGH * most):
            break
        one = wrinkling(layers, strain[t], curvature[t], temperature, factor)
        if one is not None:
            found.append(one)
            factor = min(factor, one.factor)
        lowest[np.linalg.norm(middle - middle[t], axis=1) <= apart] = np.inf
    return min(found, key=lambda w: w.factor) if found else None
