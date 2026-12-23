# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cells across the Hartmann and side layers of liquid-metal flow, and the warning for too few (package-private).

A layer needs cells through its whole thickness, not only at the wall. From every wall face a line goes inward, and each
cell that it enters within ``DEPTH`` layer thicknesses is compared with a mesh whose cells grow by 1.4 from the wall:
such a mesh with the wall cell h has the cell h + 0.4 s at the distance s. The count is the layer thickness over the
wall cell h of the coarsest such mesh that all of them fit, so a jump to coarse cells lowers it.
"""
from dataclasses import dataclass, field as data_field
import warnings

import numpy as np

__all__ = ["LayerCells", "MhdLayerWarning", "count_layers", "impermeable", "moves_the_flow", "warn_layers"]

#: |B . n| below this fraction of |B| makes a wall parallel to the field
PARALLEL = 1e-3
#: fewer cells than this across a layer raise the warning (from the interpolation error of an exponential)
MIN_HARTMANN_CELLS = 1.0
MIN_SIDE_CELLS = 2.0
#: how deep, in layer thicknesses, the cells are looked at, and the growth from cell to cell that costs nothing
DEPTH = 5.0
GROWTH = 1.4
#: barycentric coordinates of a point off the middle of an edge, a triangle and a tetrahedron
INSIDE = {2: (0.47, 0.53), 3: (0.31, 0.32, 0.37), 4: (0.23, 0.24, 0.26, 0.27)}
#: a prescribed velocity through a wall below this fraction of the speed on that face is rounding of the mesh or data
THROUGH = 1e-6
#: a computed force that could change the velocity by less than this fraction leaves nothing to warn of
STILL = 1e-6


class MhdLayerWarning(UserWarning):
    """A wall has too few cells across its boundary layer: ``layer`` is "hartmann" or "side", ``tag`` the wall.

    ``thickness`` is that of the layer in m, at the face of the wall with the fewest cells across it, or None.

    No warning does not mean a result within 1 %: the cells are counted across the walls only. In 2D with a field normal
    to the plane that varies, meshes without a warning were up to 1.6 % off in the flow rate, because their cells along
    the channel were too long for the field.
    """

    def __init__(self, message, layer=None, tag=None):
        super().__init__(message)
        self.layer = layer
        self.tag = tag
        self.thickness = None


@dataclass(frozen=True)
class LayerCells:
    """Cells across the boundary layer of each no-slip wall by tag, the smallest on the wall.

    ``thickness`` {(layer, tag): m} is that of the layer on the face with this smallest count.
    """

    hartmann: dict
    side: dict
    thickness: dict = data_field(default_factory=dict)


def impermeable(velocity, normal):
    """(W,) which faces are walls, at rest or moving: ``velocity`` (W, K, d) prescribed at the K nodes of each face.

    The velocity through the face is zero, up to ``THROUGH`` times the speed on the face or 1e-12 times the largest
    prescribed speed, or it changes sign on the face: a flat face of a rotating polygon or polyhedron has both signs.
    """
    if not len(velocity):
        return np.zeros(0, dtype=bool)
    through = np.einsum("wkd,wd->wk", velocity, normal)
    speed = np.linalg.norm(velocity, axis=2).max(axis=1)
    small = np.maximum(THROUGH*speed, 1e-12*speed.max())
    return (through.max(axis=1) <= small) == (through.min(axis=1) >= -small)


def _neighbours(cells):
    """(T, d+1) the cell across the face opposite each vertex, -1 outside."""
    count = cells.shape[1]
    faces = np.concatenate([np.sort(np.delete(cells, k, axis=1), axis=1) for k in range(count)])
    order = np.lexsort(faces.T)
    pair = np.flatnonzero(np.all(faces[order[1:]] == faces[order[:-1]], axis=1))
    out = np.full(len(faces), -1)
    a, b = order[pair], order[pair+1]
    out[a], out[b] = b % len(cells), a % len(cells)
    return out.reshape(count, len(cells)).T


def _off_middle(vertices):
    """(W, d) a point in each simplex (W, k, d), off its middle: lines from it miss the vertices of regular meshes."""
    return np.einsum("a,wad->wd", np.array(INSIDE[vertices.shape[1]]), vertices)


def _step(points, cells, cell, start, direction):
    """Where the line start + s direction (A, d) leaves each ``cell`` (A,): s, the local face, the cells' vertices."""
    vertex = points[cells[cell]]                                                      # (A, d+1, d)
    edges = vertex[:, 1:]-vertex[:, :1]
    solve = np.linalg.solve(np.swapaxes(edges, 1, 2),
                            np.stack([start-vertex[:, 0], direction], axis=-1))          # local coordinates, slope
    value = np.concatenate([1-solve[:, :, 0].sum(axis=1, keepdims=True), solve[:, :, 0]], axis=1)
    slope = np.concatenate([-solve[:, :, 1].sum(axis=1, keepdims=True), solve[:, :, 1]], axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        leave = np.where(slope < -1e-12*np.max(abs(slope), axis=1, keepdims=True), -value/slope, np.inf)
    face = np.argmin(leave, axis=1)
    return leave[np.arange(len(cell)), face], face, vertex


def _wall_cell(points, cells, across, corners, normal, owner, thickness):
    """(W,) the wall cell of the coarsest growing mesh that the cells on each inward line fit; ``corners`` (W, d)."""
    start = _off_middle(points[corners])
    cell, depth, found = owner.copy(), np.zeros(len(owner)), np.zeros(len(owner))
    active = np.arange(len(owner))
    while len(active):
        leave, face, vertex = _step(points, cells, cell[active], start[active], -normal[active])
        extent = np.ptp(np.einsum("avd,ad->av", vertex, normal[active]), axis=1)
        found[active] = np.maximum(found[active], extent-(GROWTH-1)*depth[active])
        reached = np.maximum(leave, depth[active])
        following = across[cell[active], face]
        go = (following >= 0) & (reached < DEPTH*thickness[active])
        depth[active] = reached
        cell[active] = np.where(go, following, cell[active])
        active = active[go]
    return found


def _half_chord(points, cells, across, owner, direction, planes=None):
    """(W,) half the length in the body of the line along each unit ``direction`` (W, d) through the ``owner`` cell.

    Never more than half the extent of the whole body along the direction, which it is where a line is not followed to
    the boundary within as many steps as there are cells. ``planes`` (T, d+1) marks cell faces on symmetry planes: the
    body, and a line that ends there, go on as far on the other side.
    """
    unique, back = np.unique(direction, axis=0, return_inverse=True)
    half = np.empty(len(unique))
    for start in range(0, len(unique), 256):
        half[start:start+256] = np.ptp(unique[start:start+256]@points.T, axis=1)/2
    half = half[back.ravel()]
    start = _off_middle(points[cells[owner]])
    chord, done = np.zeros(len(owner)), np.ones(len(owner), dtype=bool)
    mirrored = np.zeros(len(owner), dtype=bool)
    for sign in (1.0, -1.0):
        cell, active = owner.copy(), np.arange(len(owner))
        reached = np.zeros(len(owner))
        for _ in range(len(cells)):
            leave, face, _vertex = _step(points, cells, cell[active], start[active], sign*direction[active])
            reached[active] = np.maximum(leave, reached[active])
            following = across[cell[active], face]
            if planes is not None:
                mirrored[active] |= planes[cell[active], face]
            cell[active] = following
            active = active[following >= 0]
            if not len(active):
                break
        done[active] = False
        chord += reached
    return np.where(done, np.minimum(chord/2, half), half)*np.where(mirrored, 2.0, 1.0)


def count_layers(points, cells, labels, corners, normal, owner, field, viscosity, conductivity, *, gradient=None,
                 planes=None):
    """``LayerCells`` of W wall faces of the simplex mesh ``points`` (N, d), ``cells`` (T, d+1).

    ``labels`` (W,) names, ``corners`` (W, d) nodes, ``normal`` (W, d) outward, ``owner`` (W,) the cell on the wall,
    ``field`` (W, d) T, ``viscosity`` and ``conductivity`` (W,). ``planes`` (T, d+1): whether the face opposite each
    vertex lies on a symmetry plane.

    A wall crossed by the field has a Hartmann layer sqrt(mu/sigma)/|B . n|, one along it a side layer
    sqrt(H sqrt(mu/sigma)/|B|) with H half the length in the body of the longest field line at the wall (the
    faces of its tag; lines that cut a corner of the body are short). Where the first would be thicker than the second
    (a wall nearly along the field) the side layer is counted.

    ``gradient`` (W, 2) T/m, in 2D and in place of ``field``, is that of a field normal to the plane. A uniform one does
    nothing; one that varies couples stream function and current through its gradient G alone, with
    d^6/dn^6 = (sigma/mu) G^2 d^2/ds^2 near a wall, n across it and s along the lines of equal field. A wall that these
    lines cross has the layer sqrt(sqrt(mu/sigma)/(G |s . n|)), one along them (H sqrt(mu/sigma)/G)^(1/3) with H half
    the length of the longest such line at the wall. The thinner is counted as a side layer.
    """
    hartmann, side, used = {}, {}, {}
    if gradient is not None:
        field = np.column_stack([-gradient[:, 1], gradient[:, 0]])
    size = np.linalg.norm(field, axis=1)
    rows = np.flatnonzero((size > 0) & (conductivity > 0))
    if not len(rows):
        return LayerCells(hartmann, side)
    direction, size, labels = field[rows]/size[rows, None], size[rows], np.asarray(labels, dtype=object)[rows]
    neighbours = _neighbours(cells)
    half = _half_chord(points, cells, neighbours, owner[rows], direction, planes)
    for tag in dict.fromkeys(labels.tolist()):
        half[labels == tag] = half[labels == tag].max()
    delta = np.sqrt(viscosity[rows]/conductivity[rows])/size
    across = np.abs(np.sum(direction*normal[rows], axis=1))
    side_thickness = np.sqrt(half*delta) if gradient is None else np.cbrt(half*delta)
    hartmann_thickness = np.where(across > PARALLEL, delta/np.maximum(across, PARALLEL), np.inf)
    if gradient is not None:
        hartmann_thickness = np.sqrt(hartmann_thickness)
    crossed = hartmann_thickness <= side_thickness
    thickness = np.where(crossed, hartmann_thickness, side_thickness)
    count = thickness/_wall_cell(points, cells, neighbours, corners[rows], normal[rows], owner[rows], thickness)
    for tag in dict.fromkeys(labels.tolist()):
        for name, table, kind in (("hartmann", hartmann, crossed & (gradient is None)),
                                  ("side", side, ~crossed | (gradient is not None))):
            pick = np.flatnonzero((labels == tag) & kind)
            if len(pick):
                least = pick[np.argmin(count[pick])]
                table[tag], used[name, tag] = float(count[least]), float(thickness[least])
    return LayerCells(hartmann, side, used)


def moves_the_flow(points, current, field, velocity, viscosity):
    """Whether the computed force |J| |B| could change the velocity by more than ``STILL``: |J| |B| extent^2/(mu |u|).

    Where it could not, the solution is that without a field, as in a developed flow along B, and has no layer of the
    field. A coarse mesh cannot hide a layer this way: u x B would have to be balanced at every node of the quadratic
    velocity, in the cells at the walls too, although the exact flow is not.
    """
    extent = np.max(np.ptp(points, axis=0))
    force = np.max(np.abs(current))*np.max(np.abs(field))*extent**2
    return bool(force > STILL*np.min(viscosity)*np.max(np.abs(velocity)))


def warn_layers(layers, *, stacklevel):
    for kind, table, least in (("hartmann", layers.hartmann, MIN_HARTMANN_CELLS),
                               ("side", layers.side, MIN_SIDE_CELLS)):
        for tag, cells in table.items():
            if cells < least*(1-1e-9):
                name = "Hartmann" if kind == "hartmann" else "side"
                warning = MhdLayerWarning(
                    f"the wall {tag!r} has {cells:.3g} cells across its {name} layer, fewer than {least:g}: the flow "
                    "rate and the wall currents are not reliable if this layer carries much of the current or of the "
                    f"shear, which is not checked; make the cells there {least/cells:.3g} times thinner, through the "
                    "whole layer (galerkin.mhd_duct.rectangular_duct_mesh grades a rectangle)",
                    kind, tag)
                warning.thickness = layers.thickness.get((kind, tag))
                warnings.warn(warning, stacklevel=stacklevel+1)
