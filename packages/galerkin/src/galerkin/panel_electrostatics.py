# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Homogeneous 2D Laplace boundary panels in a rectangle: galerkin's public panel API, in SI.

Sixteen solvers for convex closed conductors inside an axis-aligned rectangle
[0, width] x [0, height], grouped by wall condition:

- ``solve_grounded_rectangle`` and ``solve_grounded_rectangle_edges``: grounded bottom, zero
  normal flux on the other walls; ``solve_grounded_corner_rectangle_edges`` adds corner-power
  densities and two-level extrapolation;
- ``solve_two_ground_rectangle`` and ``solve_two_ground_rectangle_edges``: grounded bottom
  and top, zero normal flux on the side walls; ``solve_two_ground_corner_rectangle_edges``,
  ``solve_two_ground_linear_corner_rectangle_edges`` and the three
  ``solve_two_ground_harmonic_corner_*`` solvers add corner-power densities;
  ``solve_two_ground_rectangle_ground_bands`` and ``solve_two_ground_corner_rectangle_ground_bands``
  split both grounded planes into x bands;
- ``solve_open_rectangle`` and ``solve_open_rectangle_edges``: zero normal flux on all four
  walls, with conductors held at zero potential (``ground_indices``) as the reference.

The ``*_edges`` solvers return the same whole-surface result as their plain solver, plus the
current Gram and signed current of each straight conductor edge, in one record shape
(``whole``, ``edge_owners``, ``edge_starts``, ``edge_ends``, ``edge_current_gram``,
``edge_current_integrals``, ``partition_error``) for all three wall conditions.

Units and names
---------------
The one quantity is ``box_size``, keyword-only: the rectangle's two side lengths
(width, height) in m; the rectangle starts at the origin, as ``box_size`` of
``galerkin.cavity`` does in 3D. ``polygons`` holds each conductor's vertices in m (a
positional data argument). ``panels_per_edge``, ``ground_modes`` and
``interpolation_degree`` are discretization counts; ``ground_indices``,
``signal_indices`` and ``signal_index`` select conductors by their index in
``polygons``. Text for ``box_size`` raises ``TypeError``.

The functions are thin: they read ``box_size`` and call the internal solvers of
``galerkin.laplace_boundary``, ``galerkin.laplace_two_ground``,
``galerkin.laplace_open_box`` and ``galerkin.laplace_corner_*_field`` with the
same numbers, so each result is the internal solver's result object, bit for bit.
Those modules stay internal and keep their names (``width``, ``height``,
``grounds``, ``signals``, ``signal``); refusals here name the public arguments.

Results
-------
The six result classes are the internal modules' own frozen records, re-exported
unchanged. ``capacitance_per_permittivity`` is the capacitance matrix per unit
depth divided by the absolute permittivity of the homogeneous medium, which is
dimensionless; multiply by the permittivity in F/m for a capacitance per length.
Their field names are kept as they are (the result-surface check, P3-11, is later).
See docs/packages/galerkin/panel_electrostatics.md.
"""

from __future__ import annotations

import re
from collections.abc import Sequence
from numbers import Real

import numpy as np

from . import laplace_boundary as _boundary
from . import laplace_corner_harmonic_field as _harmonic_field
from . import laplace_corner_harmonic_guard_field as _guard_field
from . import laplace_corner_harmonic_single_active_field as _single_active_field
from . import laplace_corner_linear_field as _linear_field
from . import laplace_open_box as _open_box
from . import laplace_two_ground as _two_ground
from ._public import refuse_text
from .laplace_boundary import (
    RectangleBoundaryEdgesResult,
    RectangleBoundaryGroundBandsResult,
    RectangleBoundaryResult,
)
from .laplace_open_box import OpenRectangleEdgesResult, OpenRectangleResult
from .laplace_two_ground import (
    TwoGroundRectangleEdgesResult,
    TwoGroundRectangleGroundBandsResult,
    TwoGroundRectangleResult,
)

__all__ = [
    "RectangleBoundaryResult", "RectangleBoundaryEdgesResult", "RectangleBoundaryGroundBandsResult",
    "TwoGroundRectangleResult",
    "TwoGroundRectangleEdgesResult", "TwoGroundRectangleGroundBandsResult", "OpenRectangleResult",
    "OpenRectangleEdgesResult",
    "solve_grounded_rectangle", "solve_grounded_rectangle_edges", "solve_grounded_corner_rectangle_edges",
    "solve_grounded_rectangle_ground_bands", "solve_grounded_corner_rectangle_ground_bands",
    "solve_two_ground_rectangle",
    "solve_two_ground_rectangle_edges",
    "solve_two_ground_corner_rectangle_edges", "solve_two_ground_linear_corner_rectangle_edges",
    "solve_two_ground_rectangle_ground_bands", "solve_two_ground_corner_rectangle_ground_bands",
    "solve_two_ground_harmonic_corner_three_active_edges", "solve_two_ground_harmonic_corner_guard_edges",
    "solve_two_ground_harmonic_corner_single_active_edges", "solve_open_rectangle", "solve_open_rectangle_edges",
]

#: the internal solvers' messages name their own arguments; these patterns give the public names instead
_BOX_NAMES = ((r"^width/height must lie in", "box_size: width/height must lie in"),
              (r"^(width|height) must be", r"box_size \1 must be"))


def _side_lengths(box_size):
    """``box_size`` as the (width, height) the internal solvers take, unchanged."""
    refuse_text("box_size", box_size)
    if isinstance(box_size, np.ndarray):
        if box_size.shape != (2,):
            raise ValueError("box_size must hold two side lengths (width, height) in m")
        box_size = box_size.tolist()
    if not isinstance(box_size, Sequence) or len(box_size) != 2:
        raise ValueError("box_size must hold two side lengths (width, height) in m")
    width, height = box_size
    for value in (width, height):
        if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real) or not np.isfinite(float(value)) \
                or float(value) <= 0:
            raise ValueError("box_size must hold two finite positive side lengths (width, height) in m")
    return width, height


def _call(solver, polygons, box_size, renames=(), **kwargs):
    width, height = _side_lengths(box_size)
    try:
        return solver(polygons, width=width, height=height, **kwargs)
    except ValueError as error:
        message = str(error)
        for pattern, public in (*_BOX_NAMES, *renames):
            message = re.sub(pattern, public, message)
        if message == str(error):
            raise
        raise ValueError(message) from error


def solve_grounded_rectangle(polygons, *, box_size, panels_per_edge=32, ground_modes=512,
                             interpolation_degree=10) -> RectangleBoundaryResult:
    """Solve convex closed conductors over a grounded bottom in a rectangle.

    polygons: 1..16 strictly convex, disjoint conductor boundaries strictly inside the
        rectangle, each an (n, 2) array of vertices in m without a closing duplicate.
    box_size: the rectangle's (width, height) in m; it starts at the origin.

    The bottom wall is grounded; the other three walls have zero normal flux. See
    ``galerkin.laplace_boundary.solve_grounded_rectangle`` for the admitted geometry, the
    discretization limits and the consistency gates, which this function applies unchanged.
    """
    return _call(_boundary.solve_grounded_rectangle, polygons, box_size, panels_per_edge=panels_per_edge,
                 ground_modes=ground_modes, interpolation_degree=interpolation_degree)


def solve_grounded_rectangle_edges(polygons, *, box_size, panels_per_edge=32, ground_modes=512,
                                   interpolation_degree=10) -> RectangleBoundaryEdgesResult:
    """``solve_grounded_rectangle`` with the currents of each straight conductor edge.

    ``whole`` is the ``solve_grounded_rectangle`` result of the same arguments, bit for bit;
    the grounded bottom stays its last surface and is not split. The edge fields are those of
    ``solve_two_ground_rectangle_edges``.

    As ``galerkin.laplace_boundary.solve_grounded_rectangle_edges``.
    """
    return _call(_boundary.solve_grounded_rectangle_edges, polygons, box_size, panels_per_edge=panels_per_edge,
                 ground_modes=ground_modes, interpolation_degree=interpolation_degree)


def solve_grounded_corner_rectangle_edges(polygons, *, box_size, panels_per_edge=64, ground_modes=512,
                                          interpolation_degree=24, extrapolate=True,
                                          extrapolation_stages=3) -> RectangleBoundaryEdgesResult:
    """Grounded bottom, corner-power densities on every conductor edge, per-edge currents.

    The wall condition is that of ``solve_grounded_rectangle``. With ``extrapolate`` (the
    default) the solve is repeated at half and twice ``panels_per_edge`` (then a multiple of 4
    in 32..256) and every capacitance, Gram and signed-integral entry is
    (value(n/2) - 18*value(n) + 32*value(2n)) / 15; ``extrapolation_stages=2`` gives
    2*value(2n) - value(n) (16..256), the earlier default, unchanged.

    As ``galerkin.laplace_boundary.solve_grounded_corner_rectangle_edges``.
    """
    return _call(_boundary.solve_grounded_corner_rectangle_edges, polygons, box_size,
                 panels_per_edge=panels_per_edge, ground_modes=ground_modes,
                 interpolation_degree=interpolation_degree, extrapolate=extrapolate,
                 extrapolation_stages=extrapolation_stages)


def solve_grounded_rectangle_ground_bands(polygons, *, box_size, ground_breaks, panels_per_edge=32,
                                          ground_modes=512, interpolation_degree=10) -> RectangleBoundaryGroundBandsResult:
    """``solve_grounded_rectangle_edges`` with the grounded bottom split into x bands.

    ground_breaks: 1..64 strictly increasing x positions in m strictly inside (0, width); they
        split the bottom into len+1 bands, left to right.

    ``edges`` is the ``solve_grounded_rectangle_edges`` result of the same arguments, bit for
    bit; ``band_current_gram[k]`` (1/m) and ``band_current_integrals[k]`` are band k's share of
    the whole bottom, from the solver's own cosine series integrated in closed form.
    As ``galerkin.laplace_boundary.solve_grounded_rectangle_ground_bands``.
    """
    return _call(_boundary.solve_grounded_rectangle_ground_bands, polygons, box_size, ground_breaks=ground_breaks,
                 panels_per_edge=panels_per_edge, ground_modes=ground_modes,
                 interpolation_degree=interpolation_degree)


def solve_grounded_corner_rectangle_ground_bands(polygons, *, box_size, ground_breaks, panels_per_edge=64,
                                                 ground_modes=512, interpolation_degree=24, extrapolate=True,
                                                 extrapolation_stages=3) -> RectangleBoundaryGroundBandsResult:
    """``solve_grounded_corner_rectangle_edges`` with the grounded bottom split into x bands.

    ``ground_breaks`` and the band fields as in ``solve_grounded_rectangle_ground_bands``; each
    level's bands are combined with the edges result's level weights.
    As ``galerkin.laplace_boundary.solve_grounded_corner_rectangle_ground_bands``.
    """
    return _call(_boundary.solve_grounded_corner_rectangle_ground_bands, polygons, box_size,
                 ground_breaks=ground_breaks, panels_per_edge=panels_per_edge, ground_modes=ground_modes,
                 interpolation_degree=interpolation_degree, extrapolate=extrapolate,
                 extrapolation_stages=extrapolation_stages)


def solve_two_ground_rectangle(polygons, *, box_size, panels_per_edge=32, ground_modes=128,
                               interpolation_degree=12) -> TwoGroundRectangleResult:
    """Solve convex closed conductors between a grounded bottom and a grounded top.

    box_size: the rectangle's (width, height) in m; the height is the separation of the two
    grounded planes, and the side walls have zero normal flux. ``ground_modes`` is still
    checked (an integer in 64..4096) but does not change the result. Otherwise as
    ``galerkin.laplace_two_ground.solve_two_ground_rectangle``.
    """
    return _call(_two_ground.solve_two_ground_rectangle, polygons, box_size, panels_per_edge=panels_per_edge,
                 ground_modes=ground_modes, interpolation_degree=interpolation_degree)


def solve_two_ground_rectangle_edges(polygons, *, box_size, panels_per_edge=32, ground_modes=128,
                                     interpolation_degree=12) -> TwoGroundRectangleEdgesResult:
    """``solve_two_ground_rectangle`` with the currents of each straight conductor edge.

    ``ground_modes`` is still checked (an integer in 64..4096) but does not change the result.

    As ``galerkin.laplace_two_ground.solve_two_ground_rectangle_edges``.
    """
    return _call(_two_ground.solve_two_ground_rectangle_edges, polygons, box_size, panels_per_edge=panels_per_edge,
                 ground_modes=ground_modes, interpolation_degree=interpolation_degree)


def solve_two_ground_corner_rectangle_edges(polygons, *, box_size, panels_per_edge=128, ground_modes=256,
                                            interpolation_degree=24) -> TwoGroundRectangleEdgesResult:
    """Two grounded planes, one or two all-active conductors, corner-power densities.

    As ``galerkin.laplace_two_ground.solve_two_ground_corner_rectangle_edges``.
    """
    return _call(_two_ground.solve_two_ground_corner_rectangle_edges, polygons, box_size,
                 panels_per_edge=panels_per_edge, ground_modes=ground_modes,
                 interpolation_degree=interpolation_degree)


def solve_two_ground_rectangle_ground_bands(polygons, *, box_size, ground_breaks, panels_per_edge=32,
                                            ground_modes=128,
                                            interpolation_degree=12) -> TwoGroundRectangleGroundBandsResult:
    """``solve_two_ground_rectangle_edges`` with both grounded planes split into x bands.

    ground_breaks: 1..64 strictly increasing x positions in m strictly inside (0, width); they
        split the bottom and the top plane alike into len+1 bands, left to right.

    ``edges`` is the ``solve_two_ground_rectangle_edges`` result of the same arguments, bit for
    bit; ``band_current_gram[p, k]`` (1/m) and ``band_current_integrals[p, k]`` are band k's share
    of plane p (0 bottom, 1 top), integrated like the whole plane in physical space.
    As ``galerkin.laplace_two_ground.solve_two_ground_rectangle_ground_bands``.
    """
    return _call(_two_ground.solve_two_ground_rectangle_ground_bands, polygons, box_size,
                 ground_breaks=ground_breaks, panels_per_edge=panels_per_edge, ground_modes=ground_modes,
                 interpolation_degree=interpolation_degree)


def solve_two_ground_corner_rectangle_ground_bands(polygons, *, box_size, ground_breaks, panels_per_edge=128,
                                                   ground_modes=512,
                                                   interpolation_degree=24) -> TwoGroundRectangleGroundBandsResult:
    """``solve_two_ground_corner_rectangle_edges`` with both grounded planes split into x bands.

    ``ground_breaks`` and the band fields as in ``solve_two_ground_rectangle_ground_bands``; each
    plane's cosine series is integrated over the bands in closed form. ``ground_modes`` defaults to
    512 (the edges solver's default is 256; the bands need the finer series).
    As ``galerkin.laplace_two_ground.solve_two_ground_corner_rectangle_ground_bands``.
    """
    return _call(_two_ground.solve_two_ground_corner_rectangle_ground_bands, polygons, box_size,
                 ground_breaks=ground_breaks, panels_per_edge=panels_per_edge, ground_modes=ground_modes,
                 interpolation_degree=interpolation_degree)


def solve_two_ground_linear_corner_rectangle_edges(polygons, *, box_size, panels_per_edge=64, ground_modes=256,
                                                   interpolation_degree=24) -> TwoGroundRectangleEdgesResult:
    """Two grounded planes, linear corner-power densities on every conductor edge.

    As ``galerkin.laplace_corner_linear_field.solve_two_ground_linear_corner_rectangle_edges``.
    """
    return _call(_linear_field.solve_two_ground_linear_corner_rectangle_edges, polygons, box_size,
                 panels_per_edge=panels_per_edge, ground_modes=ground_modes,
                 interpolation_degree=interpolation_degree)


def solve_two_ground_harmonic_corner_three_active_edges(polygons, *, box_size, panels_per_edge=48, ground_modes=256,
                                                        interpolation_degree=24) -> TwoGroundRectangleEdgesResult:
    """Two grounded planes, exactly three active conductors, harmonic corner densities.

    As ``galerkin.laplace_corner_harmonic_field.solve_two_ground_harmonic_corner_three_active_edges``.
    """
    return _call(_harmonic_field.solve_two_ground_harmonic_corner_three_active_edges, polygons, box_size,
                 panels_per_edge=panels_per_edge, ground_modes=ground_modes,
                 interpolation_degree=interpolation_degree)


def solve_two_ground_harmonic_corner_guard_edges(polygons, *, signal_indices, box_size, panels_per_edge=48,
                                                 ground_modes=256,
                                                 interpolation_degree=24) -> TwoGroundRectangleEdgesResult:
    """Two grounded planes, two active conductors and one guard held at zero potential.

    signal_indices: two distinct ordered indices in 0..2 of the active conductors; the
        third conductor is the guard.

    As ``galerkin.laplace_corner_harmonic_guard_field.solve_two_ground_harmonic_corner_guard_edges``
    with ``signals=signal_indices``.
    """
    renames = ((r"^signals must", "signal_indices must"), (r"^signal index must", "signal_indices entries must"),
               (r"^signal indices must", "signal_indices must"))
    return _call(_guard_field.solve_two_ground_harmonic_corner_guard_edges, polygons, box_size, renames,
                 signals=signal_indices, panels_per_edge=panels_per_edge, ground_modes=ground_modes,
                 interpolation_degree=interpolation_degree)


def solve_two_ground_harmonic_corner_single_active_edges(polygons, *, signal_index, box_size, panels_per_edge=48,
                                                         ground_modes=256,
                                                         interpolation_degree=24) -> TwoGroundRectangleEdgesResult:
    """Two grounded planes, one active conductor and two guards held at zero potential.

    signal_index: the index in 0..2 of the active conductor.

    As ``galerkin.laplace_corner_harmonic_single_active_field.solve_two_ground_harmonic_corner_single_active_edges``
    with ``signal=signal_index``.
    """
    renames = ((r"^signal index must", "signal_index must"),)
    return _call(_single_active_field.solve_two_ground_harmonic_corner_single_active_edges, polygons, box_size,
                 renames, signal=signal_index, panels_per_edge=panels_per_edge, ground_modes=ground_modes,
                 interpolation_degree=interpolation_degree)


def solve_open_rectangle(polygons, *, box_size, ground_indices, panels_per_edge=32,
                         interpolation_degree=12) -> OpenRectangleResult:
    """Solve convex closed conductors in a rectangle whose four walls have zero normal flux.

    ground_indices: the indices of the conductors held at zero potential (at least one,
        and at least one conductor stays a signal).

    As ``galerkin.laplace_open_box.solve_open_rectangle`` with ``grounds=ground_indices``.
    """
    renames = ((r"^grounds must", "ground_indices must"),)
    return _call(_open_box.solve_open_rectangle, polygons, box_size, renames, grounds=ground_indices,
                 panels_per_edge=panels_per_edge, interpolation_degree=interpolation_degree)


def solve_open_rectangle_edges(polygons, *, box_size, ground_indices, panels_per_edge=32,
                               interpolation_degree=12) -> OpenRectangleEdgesResult:
    """``solve_open_rectangle`` with the currents of each straight conductor edge.

    ``whole`` is the ``solve_open_rectangle`` result of the same arguments, bit for bit. Every
    conductor is split, the ground conductors included. The edge fields are those of
    ``solve_two_ground_rectangle_edges``.

    As ``galerkin.laplace_open_box.solve_open_rectangle_edges`` with ``grounds=ground_indices``.
    """
    renames = ((r"^grounds must", "ground_indices must"),)
    return _call(_open_box.solve_open_rectangle_edges, polygons, box_size, renames, grounds=ground_indices,
                 panels_per_edge=panels_per_edge, interpolation_degree=interpolation_degree)
