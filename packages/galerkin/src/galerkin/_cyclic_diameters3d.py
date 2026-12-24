# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module: how many nodal diameters the modes of a wheel have.

A harmonic index n holds every number of diameters n + j N, for any whole j, so the index alone does not tell. The radial, circumferential and
axial displacement are taken on rings about the axis and expanded in exp(i k angle); x and y would mix k - 1 and k + 1.
"""
import numpy as np

from ._quadratic_bulk3d import tet10_basis
from .coupling.transfer3d import SourceIndex
from .mesh3d import Mesh3D

#: rings: levels in radius and along the axis; angles in the whole circle, at least this many and this many for each sector
RADII, LEVELS, ANGLES, ANGLES_PER_SECTOR = 6, 4, 128, 8


def diameters(sector, indices, shapes):
    """(dominant number of nodal diameters (index, mode), its share of the squared displacement on the rings). Rings run through empty places as
    through a displacement of zero. ``shapes`` (index, mode, nodes, 3) are the complex amplitudes on the meshed sector."""
    linear = Mesh3D(sector.offsets[:sector.linear.num_nodes], sector.linear.tets.copy())
    radius, height = np.linalg.norm(sector.outward, axis=1), sector.offsets @ sector.axis
    start = sector.outward[sector.low[np.argmax(radius[sector.low])]]
    first = start / np.linalg.norm(start)
    second, pitch = np.cross(sector.axis, first), 2 * np.pi / sector.count
    count = int(np.ceil(max(ANGLES, ANGLES_PER_SECTOR * sector.count) / sector.count))
    angle = (np.arange(count) + 0.5) * pitch / count
    r = radius.min() + (np.arange(RADII) + 0.5) / RADII * np.ptp(radius)
    z = height.min() + (np.arange(LEVELS) + 0.5) / LEVELS * np.ptp(height)
    radial = np.multiply.outer(np.cos(angle), first) + np.multiply.outer(np.sin(angle), second)
    points = (r[:, None, None, None] * radial + z[None, :, None, None] * sector.axis).reshape(-1, 3)
    # A curved cut leaves part of the sector's angle to a neighbour: look there for what the meshed sector does not hold.
    index, tet, bary, turn = SourceIndex(linear), np.full(len(points), -1), np.zeros((len(points), 4)), np.zeros(len(points), dtype=int)
    for j in (0, 1, -1):
        open_points = np.flatnonzero(tet < 0)
        if not len(open_points):
            break
        found = index.locate(points[open_points] @ sector.turns[j % sector.count])
        inside = found.tet >= 0
        at = open_points[inside]
        tet[at], bary[at], turn[at] = found.tet[inside], found.bary[inside], j
    held = np.flatnonzero(tet >= 0)
    weights = bary[held] if sector.mesh is sector.linear else tet10_basis(bary[held])[0]
    nodes = sector.mesh.tets[tet[held]]
    around = np.cross(sector.axis, radial)
    frame = np.stack([radial, around, np.broadcast_to(sector.axis, radial.shape)], axis=1)             # (angle, component, xyz)
    here = np.arange(len(points)) % count
    dominant, share = np.zeros(shapes.shape[:2], dtype=int), np.zeros(shapes.shape[:2])
    for row, n in enumerate(indices):
        # The orders n + j N that the angles can tell apart.
        orders = n + sector.count * np.arange(-(count // 2), (count - 1) // 2 + 1)
        wave = np.exp(-1j * np.multiply.outer(angle, orders)) / count
        for mode, shape in enumerate(shapes[row]):
            value = np.zeros((len(points), 3), dtype=complex)
            moved = np.einsum("pa,pac->pc", weights, shape[nodes])
            moved = np.einsum("pcd,pd->pc", sector.turns[turn[held] % sector.count], moved) * np.exp(1j * n * pitch * turn[held])[:, None]
            value[held] = np.einsum("pcd,pd->pc", frame[here[held]], moved)
            rings = value.reshape(RADII, LEVELS, count, 3)
            power = np.einsum("r,rzko->o", r, np.abs(np.einsum("rzac,ao->rzco", rings, wave)) ** 2)
            size = np.abs(orders)
            each = np.bincount(size, weights=power)
            dominant[row, mode] = np.argmax(each)
            share[row, mode] = each.max() / each.sum() if each.sum() > 0 else 0.0
    return dominant, share
