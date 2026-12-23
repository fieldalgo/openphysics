# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The estimated error of a flow solution's pressure, and the warning when it is large.

The direct flow solves accept an answer by its velocity. Its pressure can be far less accurate: where a thin channel alone
ties a bulk to the outlet, the rounding of the flux times the channel's resistance shifts the whole bulk. The factors
of the last linear solve, applied to what the returned (velocity, pressure) leave of the equations and to three random
roundings of them, estimate that error (``_saddle_point.Factored.error`` and ``samples``). It is an estimate, not a bound,
and mostly on the large side.

Package-private: the steady flow solvers and the two-phase flow share it.
"""
import warnings

import numpy as np

#: a region is reported when its estimated pressure error exceeds this part of its own pressure scale
LEVEL = 1e-4
_TINY = np.finfo(float).tiny
_EPS = np.finfo(float).eps


def strain_stress(gradient, viscosity):
    """The largest entry of 2 mu eps in each element, from the velocity gradient (T, Q, d, d) at the element's
    quadrature points and mu, (T,) or (T, Q)."""
    twice = np.abs(gradient + np.swapaxes(gradient, -1, -2)).max(axis=(-2, -1))                   # (T, Q)
    mu = np.asarray(viscosity, dtype=float)
    return np.max((mu[:, None] if mu.ndim == 1 else mu)*twice, axis=1)


def element_scales(velocity, gradient, viscosity):
    """(largest viscous stress, viscosity x largest speed) of each element, from the velocity (T, n, d) at its nodes
    and its gradient and viscosity as in ``strain_stress``."""
    mu = np.asarray(viscosity, dtype=float)
    speed = np.sqrt(np.max(np.sum(velocity**2, axis=2), axis=1))
    return strain_stress(gradient, viscosity), (mu if mu.ndim == 1 else mu.max(axis=1))*speed


def regions_of(mesh, elements):
    """The region id of each element and the names; one unnamed region for a mesh without them."""
    ids, names = getattr(mesh, "regions", None), getattr(mesh, "region_names", None)
    if ids is None or names is None:
        return np.zeros(elements, dtype=int), [None]
    return np.asarray(ids, dtype=int), list(names)


def findings(pressure, errors, cells, nodes, sizes, stress, thickness, ids, names):
    """[(name, largest |error|, scale, that of the differences inside the region, their scale, whether the differences
    hold)] of the regions where one of the estimates ``errors`` exceeds ``LEVEL`` of the region's own pressure scale.

    ``cells`` are the elements' vertices, ``nodes`` the coordinates, ``sizes`` the elements' areas or volumes, ``stress``
    their largest viscous stress and ``thickness`` their viscosity times largest speed. The scale is the largest of the
    mean |pressure|, the mean viscous stress and viscosity x speed / extent. Means, because the pressure and the stress
    at a lid's corner grow without bound as the mesh is refined and would hide any error; per region, because in a thin
    fluid beside a thick one the thick one's pressure would; the last two keep rounding from being reported where the
    pressure is zero (a Couette flow, a uniform flow). The differences inside the region, half the range of the error, are
    held against the same scale with the pressure's mean taken off: a fluid may sit at a level far above its own
    pressure differences."""
    out = []
    for k, name in enumerate(names):
        own = ids == k
        if not np.any(own):
            continue
        c, w = cells[own], sizes[own]/np.sum(sizes[own])
        members = np.unique(c)
        extent = float(np.max(np.ptp(nodes[members], axis=0)))
        viscous = max(float(w @ stress[own]), float(np.max(thickness[own]))/extent, _TINY)
        local = pressure[c]
        scale = max(float(w @ np.mean(np.abs(local), axis=1)), viscous)
        inner = max(float(w @ np.mean(np.abs(local - w @ np.mean(local, axis=1)), axis=1)), viscous)
        own_errors = [e[members] for e in errors]
        worst = max(float(np.max(np.abs(e))) for e in own_errors)
        inside = max(0.5*float(np.ptp(e)) for e in own_errors)
        # storing the pressure itself rounds its differences: that is no finding
        differences = inside > LEVEL*inner and inside > 100*_EPS*scale
        if worst > LEVEL*scale or differences:
            out.append((name, worst, scale, inside, inner, not differences))
    return out


def largest(errors):
    """The estimate to report at the nodes: the one of ``errors`` with the largest entry, whole, so that differences of it
    are those of one possible error."""
    return max(errors, key=lambda e: float(np.max(np.abs(e), initial=0.0)))


def uncertain_forces(forces):
    """[(label, value, |estimated error|)] of the ``forces`` (label, value, error, sum of the magnitudes it is made
    of) whose error exceeds ``LEVEL`` of the value and the rounding of the largest of those sums."""
    rounding = 100*_EPS*max((made_of for *_, made_of in forces), default=0.0)
    return [(label, value, abs(error)) for label, value, error, _made_of in forces
            if abs(error) > max(LEVEL*abs(value), rounding)]


def warn(solver, found, forces=(), where="", stacklevel=3):
    """One RuntimeWarning for the regions of ``findings`` and the forces of ``uncertain_forces``, if any."""
    if not found and not forces:
        return
    parts = []
    for name, worst, scale, inside, inner, level_only in found:
        parts.append((f"in region {name!r}" if name is not None else "in the fluid")
                     + f" by about +-{worst:.2g} Pa ({worst/scale:.1e} of its mean pressure or viscous stress, {scale:.3g} Pa), "
                     + ("its level only: the pressure differences inside the region hold" if level_only else
                        f"differences inside the region by about +-{inside:.2g} Pa ({inside/inner:.1e} of theirs)"))
    text = f"{solver}: the computed pressure is uncertain{where} " + "; ".join(parts) if parts else (
        f"{solver}: computed forces are uncertain{where}")
    for label, value, error in forces:
        text += f"; {label} = {value:.6g} N by about +-{error:.2g} N"
    warnings.warn(text + ". This is an estimate, not a bound; pressure_error_estimate gives "
                  "it at every node. The system is ill-conditioned: a channel much thinner than the rest of the domain "
                  "or viscosities far apart", RuntimeWarning, stacklevel=stacklevel + 1)


class Latest:
    """Of a coupling that solves the flow again and again, only what the last solve said of its pressure."""

    def __init__(self):
        self.said = []

    def __call__(self, solve, *args, **kwargs):
        """``solve(*args, **kwargs)``; every other warning is given on."""
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            result = solve(*args, **kwargs)
        ours = [w for w in caught if issubclass(w.category, RuntimeWarning) and " uncertain" in str(w.message)]
        self.said = [str(w.message) for w in ours]
        for w in caught:
            if w not in ours:
                warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
        return result

    def warn(self, stacklevel=2):
        for text in self.said:
            warnings.warn(text, RuntimeWarning, stacklevel=stacklevel + 1)
