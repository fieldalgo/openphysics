# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A normalized residual whose scale never falls below the rows' own rounding, for Newton solvers whose
unknowns sit at an absolute level (temperatures in kelvin).

A group of rows (a part's momentum rows, its continuity rows, the free temperature rows) is measured as
max|r| / max(scale), the scale being the size of the row's terms around the solution (for the heat rows
|A| |T - anchor| + |b - H anchor|). Near rest or near equilibrium that scale is itself rounding-sized: a
difference of 1e-4 K between walls at 300 K is compared with the rounding eps 300 K of the rows. Here the scale
is at least FACTOR eps / tolerance times ``absolute``, the size of the same terms at the absolute level
(|A| |x| + |b|), so rounding alone reads at most tolerance / FACTOR: the rows' own rounding, with no new number
for the user.

Package-private: the 2D and 3D buoyant flow engines and the flow solvers' shared residual (galerkin._flow_residual)
import it so that none reads another's private names.
"""
import numpy as np

#: rounding of a row is a few eps |A| |x|; the floor puts it FACTOR times below the tolerance
FACTOR = 100.0
#: a residual below AT_ROUNDING eps max(absolute) is rounding: a stalled Newton there is reported as such
AT_ROUNDING = 1e3
#: a floor above WARN_EXCESS times the rows' own scale is warned: the difference is then resolved to about
#: eps T0 / dT without convection, and with strong convection the velocity can be wrong by percent (measured:
#: 2e-4 at 1e-7 K, 2e-3 at 1e-8 K, 1-8 % at 1e-9 K at 300 K and Ra 1e5-1e6)
WARN_EXCESS = 1e6
#: the flow solvers' momentum rows (galerkin._flow_residual): a floor above FLOW_WARN_EXCESS times the rows' own
#: (dynamic) scale is warned, above FLOW_REFUSE_EXCESS refused. A velocity is then resolved to about 1e-10 times the
#: level relative to the dynamic terms: 1e-8 and 1e-6. The heat rows' band is wider because a temperature difference
#: is one the user chose; a velocity error is not bounded by such a difference
FLOW_WARN_EXCESS = 100.0
FLOW_REFUSE_EXCESS = 1e4


def floored_ratio(residual, scale, absolute, tolerance):
    """max|residual| / max(max scale, FACTOR eps max(absolute) / tolerance); 0.0 for an empty group."""
    residual = np.asarray(residual)
    if not residual.size:
        return 0.0
    floor = FACTOR * float(np.finfo(float).eps) / float(tolerance) * float(np.max(absolute))
    return float(np.max(np.abs(residual))) / max(float(np.max(scale)), floor, float(np.finfo(float).tiny))


def at_rounding(residual, absolute, factor=AT_ROUNDING):
    """Whether max|residual| is within ``factor`` eps of the terms' absolute size (True for an empty group)."""
    residual = np.asarray(residual)
    if not residual.size:
        return True
    return float(np.max(np.abs(residual))) <= factor * float(np.finfo(float).eps) * float(np.max(absolute))


def floor_excess(scale, absolute, tolerance):
    """The floor over the rows' own largest scale (0.0 for an empty group): above 1 the floor sets the scale."""
    scale = np.asarray(scale)
    if not scale.size:
        return 0.0
    floor = FACTOR * float(np.finfo(float).eps) / float(tolerance) * float(np.max(absolute))
    return floor / max(float(np.max(scale)), float(np.finfo(float).tiny))


def resolution(level, scale):
    """eps level / scale: the relative resolution of a difference of size ``scale`` among values near ``level``
    (inf for a zero scale)."""
    scale = abs(float(scale))
    return float(np.finfo(float).eps) * abs(float(level)) / scale if scale > 0 else float("inf")
