# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Whether tetrahedra are too few or too long for a slender or thin supported solid to bend.

``slender_solids`` reads the mesh and the supports. The 3D structural solvers warn with its result
(``LinearTetrahedraLockingWarning``, ``CoarseThinPlateWarning``). See docs/packages/galerkin/slender_solid3d.md.
"""
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
import math
import warnings

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from ._public import refuse_text
from .curved_mesh3d import CurvedMesh3D
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["CoarseThinPlateWarning", "LinearTetrahedraLockingWarning", "SlenderSolid3D", "cells_across",
           "slender_solids", "slender_solids_reported"]

#: four-node tetrahedra: fewer elements than this across the thickness are reported
MIN_ACROSS = 6
#: a solid bends when it reaches at least this many thicknesses from what holds it (84 % of a cantilever's tip
#: deflection is bending at 2, by beam theory)
MIN_REACH = 2
#: four-node tetrahedra: a body that connections make of two or more solids is reported from this reach, in thicknesses:
#: two thirds of a cantilever's tip deflection is bending there at any Poisson ratio below 0.5 (beam theory with shear)
MIN_REACH_JOINED = 4 / 3
#: springs between two solids join them for the reading when their joint is at least this stiff against a piece of the more
#: compliant solid one thickness long (``_connections3d.Connected.spring_joints``). Two cubes on 2 elements across are
#: 5 to 10.5 % too stiff from 0.04 to 0.1 and not reported; at 4 across, 0.1 is 4.9 % too stiff and reported
SPRING_LINK = 0.1
#: the advised size leaves this room below the limit: a mesh's elements come out up to 1.36 times the size asked for
#: (45 meshes of simcase, both routes)
ROOM = 1.5
#: ten-node tetrahedra: a plate is reported when size^2 / (thickness reach) exceeds this
MAX_PLATE_RATIO = 1
#: ten-node tetrahedra: a plate is at least this many elements wide in both directions; a bar is not affected
PLATE_ELEMENTS = 2
#: relative rounding allowance of the comparisons
ROUNDING = 1e-9


_REPORTED = ContextVar("slender_solids_reported", default=False)


class LinearTetrahedraLockingWarning(UserWarning):
    """Four-node tetrahedra are too few across a slender solid: the result is too stiff in bending."""


class CoarseThinPlateWarning(UserWarning):
    """Ten-node tetrahedra are too long for a thin plate: the result is too stiff in bending."""


@dataclass(frozen=True)
class SlenderSolid3D:
    """One solid that is reported. Lengths are in metres.

    ``thickness`` is the solid's extent along ``axis`` (0, 1, 2), ``reach`` the largest distance from its supports in the
    plane normal to that axis, ``element_extent`` the largest size (a tetrahedron's largest extent along x, y or z) such that
    tetrahedra of at least that size fill half of the solid's volume,
    ``advised_extent`` an element size to ask a mesher for, at which it is not reported, and ``element_order`` 1 or 2.
    """

    axis: int
    thickness: float
    reach: float
    element_extent: float
    advised_extent: float
    element_order: int

    @property
    def elements_across(self) -> float:
        """The thickness over ``element_extent``."""
        return self.thickness / self.element_extent

    @property
    def plate_ratio(self) -> float:
        """``element_extent`` squared over thickness times reach: the error of ten-node plates follows it."""
        return self.element_extent ** 2 / (self.thickness * self.reach)


def _half_volume_size(sizes, volumes):
    """The largest of ``sizes`` such that elements of at least that size fill half of the volume. By volume, not by count:
    a mesh refined at its support has most of its elements there."""
    order = np.argsort(-sizes, kind="stable")
    filled = np.cumsum(volumes[order])
    return float(sizes[order][np.searchsorted(filled, 0.5 * filled[-1] * (1 - ROUNDING))])


def _groups(labels):
    order = np.argsort(labels, kind="stable")
    return np.split(order, np.flatnonzero(np.diff(labels[order])) + 1)


def _bodies(nodes, cells, prescribed_displacement, ties=None):
    """For each solid (cells joined by shared nodes, and by the node pairs ``ties``): the numbers of its cells, its extents
    along x, y and z, a function of an axis that gives its reach there, or None when nothing holds it along the axis, and
    the number of solids that shared nodes alone make of it."""
    rows = np.repeat(cells[:, 0], cells.shape[1] - 1)
    ends = np.column_stack((rows, cells[:, 1:].ravel()))
    alone = None
    if ties is not None and len(ties):
        alone = connected_components(coo_matrix((np.ones(len(ends)), ends.T), shape=(len(nodes), len(nodes))),
                                     directed=False)[1]
        ends = np.concatenate((ends, ties))
    graph = coo_matrix((np.ones(len(ends)), ends.T), shape=(len(nodes), len(nodes)))
    labels = connected_components(graph, directed=False)[1]
    held = np.zeros((len(nodes), 3), dtype=bool)
    keys = np.array(list(prescribed_displacement), dtype=np.int64).reshape(-1, 2)
    held[keys[:, 0], keys[:, 1]] = True
    owned = {int(labels[cells[mine[0], 0]]): mine for mine in _groups(labels[cells[:, 0]])}
    for members in _groups(labels):
        mine = owned.get(int(labels[members[0]]))
        if mine is None:                                # a node of no cell
            continue
        x = nodes[members]

        def reach(axis, members=members, x=x):
            holders = members[held[members, axis]]
            plane = [k for k in range(3) if k != axis]
            return float(cKDTree(nodes[holders][:, plane]).query(x[:, plane])[0].max()) if len(holders) else None
        solids = 1 if alone is None else len(np.unique(alone[cells[mine, 0]]))
        yield mine, np.ptp(x, axis=0), reach, solids


def cells_across(mesh, *, prescribed_displacement):
    """The fewest cells of a ``HexMesh3D`` across the thickness of a solid that reaches at least 2
    thicknesses from its supports: ``(cells, axis, thickness, reach)``, or None when no solid does (``slender_solids``).
    A mean over a cell leaves out about one part in ``cells`` of the bending stress at the surface."""
    from .hexahedra import HexMesh3D
    if not isinstance(mesh, HexMesh3D):
        raise TypeError("cells_across takes a galerkin.hexahedra.HexMesh3D")
    refuse_text("prescribed_displacement", prescribed_displacement)
    corners = np.asarray(mesh.hexes, dtype=np.int64)
    nodes = np.asarray(mesh.nodes, dtype=float)
    extent, volumes = np.ptp(nodes[corners], axis=1), np.asarray(mesh.volumes(), dtype=float)
    used, local = np.unique(corners, return_inverse=True)
    number = np.full(len(nodes), -1)
    number[used] = np.arange(len(used))
    held = [(number[n], c) for n, c in prescribed_displacement if n < len(nodes) and number[n] >= 0]
    worst = None
    for mine, extents, reach, _ in _bodies(nodes[used], local.reshape(-1, 8), held):
        for axis in range(3):
            across = extents[axis] / _half_volume_size(extent[mine, axis], volumes[mine])
            if worst is not None and across >= worst[0]:
                continue
            far = reach(axis)
            if far is not None and far >= MIN_REACH * extents[axis] * (1 - ROUNDING):
                worst = float(across), axis, float(extents[axis]), far
    return worst


def slender_solids(mesh, *, prescribed_displacement) -> list:
    """The solids of a ``Mesh3D``, ``QuadraticMesh3D`` or ``CurvedMesh3D`` (metres) that bend on too few or too long
    elements, worst first.

    ``prescribed_displacement`` is the solvers': its (node, component) keys are the supports, whatever their values. A
    solid is a set of tetrahedra joined by shared nodes. Along each axis its thickness is its extent and its reach
    is the largest distance, in the plane normal to the axis, from its nodes to the nearest one whose displacement along
    the axis is prescribed: 0 for a solid held over its base. A solid is reported when its reach is at least 2
    thicknesses and, on four-node tetrahedra, fewer than 6 elements lie across the thickness; on ten-node tetrahedra,
    size^2 / (thickness reach) exceeds 1 in a solid at least 2 elements wide in both other directions. The elements of
    a curved mesh are measured between their vertices.

    The load is not looked at, so a bar in pure tension is reported too. The outer box of each solid is read, so a thin
    part of a thick solid, a tube, a shell or an L-shape is not.
    """
    return _slender(mesh, prescribed_displacement)


def _slender(mesh, prescribed_displacement, ties=None, joined=MIN_REACH):
    """``slender_solids``, with the solids that the node pairs ``ties`` join read as one; on four-node tetrahedra such a
    body of two or more solids is reported from ``joined`` thicknesses."""
    if isinstance(mesh, (QuadraticMesh3D, CurvedMesh3D)):
        order, linear = 2, mesh.linear_mesh
    elif isinstance(mesh, Mesh3D):
        order, linear = 1, mesh
    else:
        raise TypeError("slender_solids takes a galerkin.Mesh3D, QuadraticMesh3D or CurvedMesh3D")
    refuse_text("prescribed_displacement", prescribed_displacement)
    nodes = np.asarray(mesh.nodes, dtype=float)
    tets = np.asarray(mesh.tets, dtype=np.int64)
    largest = np.ptp(np.asarray(linear.nodes)[np.asarray(linear.tets)], axis=1).max(axis=1)
    volumes = np.asarray(linear.volumes(), dtype=float)
    found = []
    for mine, extents, reaches, solids in _bodies(nodes, tets, prescribed_displacement, ties):
        size = _half_volume_size(largest[mine], volumes[mine])
        least = joined if order == 1 and solids > 1 else MIN_REACH
        worst = None
        for axis in range(3):
            thickness = float(extents[axis])
            if order == 1 and thickness >= MIN_ACROSS * size * (1 - ROUNDING):
                continue
            if order == 2 and np.delete(extents, axis).min() < PLATE_ELEMENTS * size * (1 - ROUNDING):
                continue
            reach = reaches(axis)
            if reach is None or reach < least * thickness * (1 - ROUNDING):
                continue
            if order == 2 and size ** 2 <= MAX_PLATE_RATIO * thickness * reach * (1 + ROUNDING):
                continue
            advised = (thickness / MIN_ACROSS if order == 1 else math.sqrt(MAX_PLATE_RATIO * thickness * reach)) / ROOM
            solid = SlenderSolid3D(axis, thickness, reach, size, advised, order)
            if worst is None or _severity(solid) > _severity(worst):
                worst = solid
        if worst is not None:
            found.append(worst)
    return sorted(found, key=_severity, reverse=True)


def _severity(solid):
    return 1 / solid.elements_across if solid.element_order == 1 else solid.plate_ratio


@contextmanager
def slender_solids_reported(found=None):
    """Keep the solvers inside the ``with`` block from warning: for a caller that reports ``slender_solids`` itself.

    ``found``, a list, is given what the solvers would have warned of, one ``SlenderSolid3D`` a solid and the worst of a
    solve first. A solver knows supports that a caller may not, such as those that links and springs make."""
    if found is not None and not isinstance(found, list):
        raise TypeError(f"found must be a list to fill, or None, not {type(found).__name__}")
    token = _REPORTED.set(True if found is None else found)
    try:
        yield
    finally:
        _REPORTED.reset(token)


def warn_slender_solids(mesh, prescribed_displacement, four_node=True):
    """The solvers' warning, one a solve, at the line that called the solver; nothing inside ``slender_solids_reported``.
    four_node=False: the solver judges four-node tetrahedra by its own result, so only ten-node ones are looked at."""
    if _REPORTED.get() is not True and (four_node or isinstance(mesh, QuadraticMesh3D)):
        _warn(slender_solids(mesh, prescribed_displacement=prescribed_displacement))


def warn_joined_solids(mesh, system):
    """``warn_slender_solids`` for a ``_connections3d.Connected``: each solid alone, those that bonds and pretension
    sections join as one, then with the rigid links that hold two solids, then with all links. The three are read again
    with the springs whose joint is at least ``SPRING_LINK`` stiff joining too and holding alone, and with bodies of two
    or more solids reported from ``MIN_REACH_JOINED`` thicknesses on four-node tetrahedra. The worst reading counts: a
    link over four legs of joined blocks makes one wide box of them. Whether one was found, or the caller reports
    ``slender_solids`` itself."""
    if _REPORTED.get() is True:
        return True
    worst, subject = _slender(mesh, system.holders()), "the solid is"
    readings = [(system.ties(most=most), None, MIN_REACH) for most in (0, 2, None)]
    readings += [(system.ties(most=most, springs=SPRING_LINK), SPRING_LINK, MIN_REACH_JOINED) for most in (0, 2, None)]
    read = set()
    for ties, springs, joined in readings:
        key = (ties.tobytes(), springs, joined)                       # the same reading twice gives the same result
        if not len(ties) or key in read:
            continue
        read.add(key)
        found = _slender(mesh, system.holders(ties, springs), ties, joined)
        if found and (not worst or _severity(found[0]) > _severity(worst[0]) * (1 + ROUNDING)):
            worst, subject = found, "the joined solids are"
    _warn(worst, subject)
    return bool(worst)


def _warn(found, subject="the solid is"):
    """The warning of the first of ``found``, or the records themselves to a caller's list."""
    if isinstance(_REPORTED.get(), list):
        _REPORTED.get().extend(found)
        return
    if not found:
        return
    solid = found[0]
    others = "" if len(found) == 1 else f" ({len(found)} separate solids are; this is the worst)"
    said = (f"{subject} {solid.thickness:.3g} m thick along {'xyz'[solid.axis]} and "
            f"{'reaches' if subject.endswith(' is') else 'reach'} {solid.reach:.3g} m from "
            f"{'its' if subject.endswith(' is') else 'their'} supports")
    if solid.element_order == 1:
        warnings.warn(f"{said}, on four-node tetrahedra about {solid.element_extent:.3g} m long, "
                      f"{solid.elements_across:.2g} to the thickness{others}: too stiff in bending, so deflections come out "
                      f"too small and frequencies too high. Use at least {MIN_ACROSS} across the thickness, and no longer elements along the solid, or second-order elements (QuadraticMesh3D, galerkin.hexahedra). "
                      "A solid that does not bend is not affected", LinearTetrahedraLockingWarning, stacklevel=4)
    else:
        warnings.warn(f"{said}, on ten-node tetrahedra about {solid.element_extent:.3g} m long{others}: too stiff in a thin "
                      "plate held on its sides, so deflections come out too small and frequencies too high. Use elements "
                      f"of at most {solid.advised_extent:.3g} m, or a shell (galerkin.shell)", CoarseThinPlateWarning,
                      stacklevel=4)
