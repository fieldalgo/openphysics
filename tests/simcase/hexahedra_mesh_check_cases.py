# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The cases of the mesh check on hexahedra whose exact field is known (test_hexahedra_mesh_check.py): ``CASES[name](n, order)``
gives the ``Pair`` of a grid of box cells and of that grid with every cell halved each way. Young's modulus is 1. The fields are those of
``solid_mesh_check_cases``; the bodies are boxes, so a finite peak is that of a cavity whose surface touches the box from outside."""
from __future__ import annotations

from dataclasses import dataclass
from functools import partial

import numpy as np

import rectangle_mesh_check_cases as flat
import solid_mesh_check_cases as solid
from galerkin.hexahedra import HexMesh3D, QuadraticHexMesh3D, box_hex_mesh, solve_elasticity_hex_3d
from simcase.mechanics3d import von_mises


@dataclass
class Pair:
    meshes: tuple                       # of 8- or 27-node cells
    displacement: tuple
    exact: object                       # of points (N, 3)
    mean: tuple                         # von Mises stress of the cell means (H,)
    corner: tuple                       # and at the corners (H, 8)
    exponent: float | None = None       # of the line x = y = 0
    peak: float | None = None           # exact


def pair(grid, order, exact, held, nu, **k):
    """``grid(m)``: the mesh with ``m`` times the cells each way; ``held(mesh)``: [(nodes, components)] at the exact displacement."""
    meshes, solved = [], []
    for m in (1, 2):
        mesh = grid(m) if order == 1 else QuadraticHexMesh3D.from_mesh(grid(m))
        given = {}
        for nodes, components in held(mesh):
            u = exact(mesh.nodes[nodes])
            given.update({(int(i), c): float(u[j, c]) for j, i in enumerate(nodes) for c in components})
        meshes.append(mesh)
        solved.append(solve_elasticity_hex_3d(mesh, youngs_modulus=1.0, poisson_ratio=nu, prescribed_displacement=given, **k))
    corner = [np.asarray(s.corner_stress) for s in solved]
    return Pair(tuple(meshes), tuple(np.asarray(s.displacement) for s in solved), exact,
                tuple(von_mises(np.asarray(s.stress)) for s in solved),
                tuple(von_mises(c.reshape(-1, 3, 3)).reshape(c.shape[:2]) for c in corner))


def _box(low, high, cells):
    return lambda m: box_hex_mesh(*(np.linspace(a, b, m * n + 1) for a, b, n in zip(low, high, cells)))


def _on_box(mesh, low, high):
    p = mesh.nodes
    return np.flatnonzero(np.any((np.abs(p - low) < 1e-9) | (np.abs(p - high) < 1e-9), axis=1))


def sine(nu, n, order):
    low, high = np.zeros(3), np.ones(3)
    return pair(_box(low, high, (n,) * 3), order, partial(solid.sine_displacement, nu=nu),
                lambda m: [(_on_box(m, low, high), (0, 1, 2))], nu)


def _bar(length, n):
    return _box((0, -0.5, -0.5), (length, 0.5, 0.5), (length * n, n, n))


def bending(length, n, order):
    pull = lambda p, normal: np.column_stack([p[:, 2] * normal[:, 0], 0 * p[:, 0], 0 * p[:, 0]])        # noqa: E731
    return pair(_bar(length, n), order, solid.bending_displacement, solid._three_points(length), 0.3, traction={"x0": pull, "x1": pull})


def end_shear(length, n, order):
    f = partial(flat.cantilever_field, length=float(length), half=0.5, youngs_modulus=1.0, poisson_ratio=0.0, plane="stress", load=1.0)

    def u(p):
        v = np.asarray(f(np.asarray(p)[:, [0, 2]])[0])
        return np.column_stack([v[:, 0], 0 * v[:, 0], v[:, 1]])

    def traction(p, normal):
        xx, zz, xz = np.asarray(f(np.asarray(p)[:, [0, 2]])[1]).T
        return np.column_stack([xx * normal[:, 0] + xz * normal[:, 2], 0 * xx, xz * normal[:, 0] + zz * normal[:, 2]])
    return pair(_bar(length, n), order, u, solid._three_points(length), 0.0,
                traction=dict.fromkeys(("x0", "x1", "y0", "y1", "z0", "z1"), traction))


# ----------------------------------------------------------------------------- a line without an upper limit: x = y = 0

HEIGHT = 0.5


def _sector(angle, n):
    """The quadrants of [-1, 1]^2 from 0 to ``angle`` degrees, ``n`` cells to a quadrant's side, drawn out along z."""
    def grid(m):
        b = box_hex_mesh(np.linspace(-1, 1, 2 * m * n + 1), np.linspace(-1, 1, 2 * m * n + 1), np.linspace(0, HEIGHT, max(1, m * n // 2) + 1))
        c = b.nodes[b.hexes].mean(axis=1)
        kept = np.degrees(np.arctan2(c[:, 1], c[:, 0])) % 360 < angle
        used, local = np.unique(b.hexes[kept], return_inverse=True)
        return HexMesh3D(b.nodes[used], local.reshape(-1, 8))
    return grid


def _polar(p, w):
    r, t = np.hypot(p[:, 0], p[:, 1]), np.arctan2(p[:, 1], p[:, 0]) % (2 * np.pi)
    return r, np.where((r < 1e-12) | (t > w + 1e-6), 0.0, t)


def _outer(m):
    return np.flatnonzero(np.abs(m.nodes[:, :2]).max(axis=1) > 1 - 1e-9)


def _ends(m):
    return np.flatnonzero((m.nodes[:, 2] < 1e-9) | (m.nodes[:, 2] > HEIGHT - 1e-9))


def line_plane_strain(angle, faces, n, order, nu=0.3):
    kappa, mu, w = 3 - 4 * nu, 1 / (2 * (1 + nu)), np.radians(angle)
    exponent, c = flat.corner_exponent(angle, faces, kappa)

    def exact(p):
        r, t = _polar(p, w)
        ur, ut = (np.array([flat.williams(exponent, float(q), kappa) for q in t]) @ c)[:, :2].T / (2 * mu)
        s = np.where(r > 0, r, 1.0) ** exponent * (r > 1e-12)
        return np.column_stack([s * (ur * np.cos(t) - ut * np.sin(t)), s * (ur * np.sin(t) + ut * np.cos(t)), 0 * r])

    def held(m):
        return [(_outer(m), (0, 1, 2)), (_ends(m), (2,))] + [
            (np.flatnonzero(solid._on(m.nodes, a)), (0, 1, 2)) for a, f in zip((0.0, w), faces) if f == "clamped"]
    out = pair(_sector(angle, n), order, exact, held, nu)
    out.exponent = exponent
    return out


def line_antiplane(angle, faces, n, order):
    w, free = np.radians(angle), faces == ("free", "free")
    exponent = np.pi / w if free else np.pi / (2 * w)

    def exact(p):
        r, t = _polar(p, w)
        u = r ** exponent * (np.cos if free else np.sin)(exponent * t)
        return np.column_stack([0 * u, 0 * u, u])

    def held(m):
        return [(np.union1d(_outer(m), _ends(m)), (0, 1, 2))] + (
            [] if free else [(np.flatnonzero(solid._on(m.nodes, 0.0)), (0, 1, 2))])
    out = pair(_sector(angle, n), order, exact, held, 0.3)
    out.exponent = exponent
    return out


# ----------------------------------------------------------------------------- finite peaks

def _beside(displacement, low, high, peak, n, order):
    low, high = np.array(low, dtype=float), np.array(high, dtype=float)
    out = pair(_box(low, high, (n,) * 3), order, displacement, lambda m: [(_on_box(m, low, high), (0, 1, 2))], 0.3)
    out.peak = peak
    return out


_AXIAL, _HOOP = 45 / 22, (15 * 0.3 - 3) / (2 * (7 - 5 * 0.3))
FREE, CLAMPED = "free", "clamped"
CELLS, ACROSS, ORDERS = (2, 4, 8), (1, 2, 4), (1, 2)
SMOOTH = {
    **{f"sine, nu {v}": (partial(sine, v), CELLS) for v in (0.3, 0.49, 0.499)},
    **{f"bending {a}": (partial(bending, a), ACROSS) for a in (5, 10, 20)},
    **{f"end shear {a}": (partial(end_shear, a), ACROSS) for a in (5, 10, 20)}}
LINES = {
    **{f"plane strain {f[0]}-{f[1]} {w}": (partial(line_plane_strain, w, f), CELLS) for w, f in (
        (270, (FREE, FREE)), (90, (CLAMPED, FREE)), (270, (CLAMPED, CLAMPED)))},
    **{f"antiplane {f[0]}-{f[1]} {w}": (partial(line_antiplane, w, f), CELLS) for w, f in (
        (270, (FREE, FREE)), (180, (CLAMPED, FREE)))}}
FINITE = {
    "beside a hole": (partial(_beside, solid.hole_displacement, (1, -1, 0), (3, 1, 1), float(np.sqrt(3**2 - 3 * 0.9 + 0.9**2))), CELLS),
    "beside a cavity": (partial(_beside, solid.cavity_displacement, (1, -1, -1), (3, 1, 1),
                                float(np.sqrt(_AXIAL**2 - _AXIAL * _HOOP + _HOOP**2))), CELLS)}
