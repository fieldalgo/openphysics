# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The normalized residual of a flow solver's nonlinear system, shared by galerkin.navier_stokes,
galerkin.non_newtonian, galerkin.navier_stokes3d, galerkin.transient_navier_stokes, galerkin.transient_navier_stokes3d
and galerkin.level_set (and, through them, galerkin.fsi).

Each part (momentum at the free velocity components, continuity, the pressure gauge) is divided by its own
scale, the largest magnitude of the terms that make it up, and the largest of these ratios is the residual.
One common bound over all parts would mix units (momentum in N/m or N, continuity in m^2/s or m^3/s): when the
viscosity is small next to the domain size, the continuity scale then hides the momentum residual and the
stop depends on the choice of units.

The momentum part is measured against the pressure measured from its own reference (``momentum``). A constant
pressure p0 and the matching traction -p0 n cancel exactly in the residual, but at their absolute level they fill
the scale |B^T| |p| + |load|, which then hides the flow: at p0 = 1e9 Pa the Stokes start passed the old stop. Here
p_ref is the median pressure over the pressure nodes of each connected fluid region, l' = load - B^T (p_ref 1) the
shifted load, and the dynamic scale S_dyn is the old scale with |B^T| |p - p_ref| and |l'| in place of |B^T| |p| and
|load|; the residual is unchanged. The stop is galerkin._rounding_floor.floored_ratio(r, S_dyn, S_abs, tolerance),
S_abs the old (absolute) scale: max|r| <= max(tolerance S_dyn, F), F = FACTOR eps S_abs the rows' own rounding.
L = F / (tolerance S_dyn), the factor by which rounding limits the stop, is kept (``Rounding``) and banded by
``check``: up to FLOW_WARN_EXCESS silent, up to FLOW_REFUSE_EXCESS a FlowRoundingWarning, above refused
(ValueError). A part at rest (its driving max(|l'| + |B^T| |p - p_ref|) at most F) is accepted at any L.
"""
import warnings
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from ._rounding_floor import FACTOR, FLOW_REFUSE_EXCESS, FLOW_WARN_EXCESS, floor_excess, floored_ratio

_EPS = float(np.finfo(float).eps)
#: the flow solvers' normalized-residual tolerance (every solver of the module docstring stops there)
TOLERANCE = 1e-10


class FlowRoundingWarning(UserWarning):
    """Rounding at the absolute pressure level limits a flow solver's stop: the floor F = 100 eps S_abs of the
    momentum rows is more than 100 times the tolerance times their dynamic scale S_dyn (``rounding_level`` of the
    result), so the velocity is resolved to about 1e-10 rounding_level of the dynamic terms only. The remedy is to
    solve in gauge pressure: subtract a reference pressure from the tractions. Above 1e4 the solve is refused."""


def normalized(parts, scales):
    """max over the parts of max |r| / max(max s, tiny); an empty part counts 0."""
    out = 0.0
    for residual, scale in zip(parts, scales):
        if len(residual):
            out = max(out, float(np.max(np.abs(residual))) / max(float(np.max(scale)), np.finfo(float).tiny))
    return out


def pressure_groups(cells, count):
    """The pressure nodes of each connected fluid region: a list of index arrays, one per connected component of
    the cells (rows of vertex indices; their pressure nodes) among nodes 0 .. count-1 that a cell uses."""
    cells = np.asarray(cells, dtype=int)
    rows = np.repeat(cells[:, :1], cells.shape[1] - 1, axis=1).ravel()
    graph = sp.coo_matrix((np.ones(len(rows)), (rows, cells[:, 1:].ravel())), shape=(count, count))
    _n, labels = connected_components(graph, directed=False)
    used = np.zeros(count, dtype=bool)
    used[cells.ravel()] = True
    nodes = np.flatnonzero(used)
    return [nodes[labels[nodes] == label] for label in np.unique(labels[nodes])]


def reference(pressure, groups):
    """The reference pressure at every node: the median of the pressure iterate over its region's nodes."""
    pressure = np.asarray(pressure, dtype=float)
    ref = np.zeros_like(pressure)
    for group in groups:
        ref[group] = np.median(pressure[group])
    return ref


@dataclass(frozen=True)
class Momentum:
    """A momentum part at its free rows: the residual, the dynamic scale S_dyn, the absolute scale S_abs and the
    driving D = |l'| + |B^T| |p - p_ref|; ``pressure_level`` the largest |p_ref| (Pa)."""
    residual: np.ndarray
    dynamic: np.ndarray
    absolute: np.ndarray
    driving: np.ndarray
    pressure_level: float


def momentum(residual, terms, BT, pressure, groups, load, free):
    """The momentum part at the free rows from the full-row residual, ``terms`` the magnitudes of its terms other
    than the pressure and the load (|A| |u| + |C| |u|, plus c |M| |u| + |history| in a transient), the transposed
    divergence B^T, the pressure iterate, its regions (pressure_groups) and the load."""
    ref = reference(pressure, groups)
    absBT = abs(BT)
    shifted = load - BT @ ref
    driving = np.abs(shifted) + absBT @ np.abs(pressure - ref)
    absolute = terms + absBT @ np.abs(pressure) + np.abs(load)
    level = float(np.max(np.abs(ref))) if ref.size else 0.0
    return Momentum(residual[free], (terms + driving)[free], absolute[free], driving[free], level)


def ratio(part, tolerance):
    """The momentum part's stop ratio, max|r| / max(S_dyn, F / tolerance) (galerkin._rounding_floor)."""
    return floored_ratio(part.residual, part.dynamic, part.absolute, tolerance)


@dataclass(frozen=True)
class Rounding:
    """The rounding state of an accepted momentum part: ``level`` L = F / (tolerance S_dyn) (0.0 when S_abs = 0),
    ``at_rest`` whether its driving is at most F, ``pressure_level`` the largest |p_ref| (Pa) and ``dynamic`` S_dyn."""
    level: float
    at_rest: bool
    pressure_level: float
    dynamic: float


NONE = Rounding(0.0, True, 0.0, 0.0)


def rounding(part, tolerance):
    """The Rounding of a momentum part."""
    if not part.residual.size:
        return NONE
    floor = FACTOR * _EPS * float(np.max(part.absolute))
    return Rounding(floor_excess(part.dynamic, part.absolute, tolerance), bool(np.max(part.driving) <= floor),
                    part.pressure_level, float(np.max(part.dynamic)))


def worst(states):
    """The Rounding that decides the bands among several (parts or steps): the largest level among those not at
    rest, else the largest level."""
    states = list(states) or [NONE]
    moving = [s for s in states if not s.at_rest]
    return max(moving or states, key=lambda s: s.level)


def message(state, tolerance, unit):
    return (f"rounding at the absolute pressure level limits the flow's stop: the pressure level is "
            f"{state.pressure_level:.3g} Pa against momentum terms of {state.dynamic:.3g} {unit} measured from it, so "
            f"rounding allows the velocity only to about {tolerance * state.level:.1e} of them (rounding_level "
            f"{state.level:.3g}, warned above {FLOW_WARN_EXCESS:g}, refused above {FLOW_REFUSE_EXCESS:g}); solve in "
            "gauge pressure: subtract a reference pressure from the tractions (traction + p_ref n in place of a "
            "traction -p n)")


def check(state, tolerance, unit, warn=True):
    """Refuse (ValueError) an accepted state above FLOW_REFUSE_EXCESS and, with ``warn``, warn once
    (FlowRoundingWarning) above FLOW_WARN_EXCESS; a state at rest passes at any level. Returns state.level."""
    if not state.at_rest:
        if state.level > FLOW_REFUSE_EXCESS:
            raise ValueError(message(state, tolerance, unit))
        if warn and state.level > FLOW_WARN_EXCESS:
            warnings.warn(message(state, tolerance, unit), FlowRoundingWarning, stacklevel=3)
    return float(state.level)
