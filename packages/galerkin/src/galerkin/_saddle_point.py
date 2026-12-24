# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Acceptance of a direct solve of the Stokes saddle-point system [[A, B^T, 0], [B, 0, c], [0, c^T, 0]].

Package-private: galerkin._stokes_common and galerkin.stokes3d share it.
"""
import numpy as np

_TOLERANCE = 1e-10
_TINY = np.finfo(float).tiny


def unresolved(system, x, b, velocities, pressures):
    """The name of the equation that ``x`` does not solve to 1e-10, or None.

    The rows are ``velocities`` momentum rows, ``pressures`` continuity rows and at most one row for the mean
    pressure. Momentum and continuity have different units, so one common scale can hide either: with a large
    viscosity over length the momentum terms are large and a velocity that does not conserve mass passes. Each is
    therefore judged against its own terms. The velocity in the continuity scale is at least the momentum terms over
    the largest entry of their row of A, the size at which a velocity rounds, so a fluid at rest under a load passes.
    In a very thin domain (length over gap from about 1e4) that term is large and can still hide a wrong velocity.
    """
    if not np.all(np.isfinite(x)):
        return "system"
    residual = np.abs(system @ x - b)
    rows = abs(system.tocsr())
    terms = rows @ np.abs(x) + np.abs(b)
    if np.max(residual) > _TOLERANCE * max(np.max(terms), _TINY):
        return "system"
    n, end = velocities, velocities + pressures
    if n and np.max(residual[:n]) > _TOLERANCE * max(np.max(terms[:n]), _TINY):
        return "momentum"
    largest = rows[:n, :n].max(axis=1).toarray().ravel() if n else np.zeros(0)
    speed = np.divide(terms[:n], largest, out=np.zeros(n), where=largest > 0)
    continuity = terms[n:end] + rows[n:end, :n] @ speed
    if pressures and np.max(residual[n:end]) > _TOLERANCE * max(np.max(continuity), _TINY):
        return "continuity"
    return None


def refusal(part):
    """The error message for ``part`` of ``unresolved``."""
    message = "Stokes solve failed the normalized residual tolerance"
    if part == "system":
        return message + " (singular or ill-conditioned)"
    return (message + f" of the {part} equation: the viscosity over the smallest dimension of the flow (a gap, a "
            "radius) is too large or too small for the direct solve in these units. Divide the viscosity (every stress "
            "and viscosity of a non-Newtonian law), the density, the tractions and the body forces by one number that "
            "brings it near 1 Pa s/m: the velocity stays the same and the pressure is divided by that number")


def refuse_free_motion(points, component, axisymmetric=False):
    """ValueError when the held velocity components leave the fluid a rigid motion: a uniform velocity or a rotation has
    no viscous stress, so any amount of it can be added to a steady flow and the solve would return an arbitrary one.

    points: (K, 2 or 3) m, the places of the held components; component: (K,) integers, their direction. axisymmetric:
    (r, z) coordinates, where only the motion along the axis has no stress. A steady flow with inertia is no exception:
    a uniform velocity satisfies its equations too."""
    dimensions = points.shape[1]
    if axisymmetric:
        rows, translations = (component == 1).astype(float)[:, None], [1]
    else:
        translations = list(range(dimensions))
        centred = points - points.mean(axis=0) if len(points) else points
        centred = centred / max(float(np.max(np.abs(centred), initial=0.0)), _TINY)
        rows = [component == axis for axis in translations]
        for a, b in ((0, 1), (1, 2), (2, 0))[:1 if dimensions == 2 else 3]:          # the rotation that turns a to b
            rows.append(np.where(component == b, centred[:, a], 0.0) - np.where(component == a, centred[:, b], 0.0))
        rows = np.stack(rows, axis=1).astype(float)
    motions = rows.shape[1]
    values = np.linalg.svd(rows, compute_uv=False) if len(rows) else np.zeros(0)
    left = motions - int(np.sum(values > 1e-9 * np.max(values, initial=_TINY)))
    if not left:
        return
    names = "rz" if axisymmetric else "xyz"
    along = [names[axis] for axis in translations if not np.any(component == axis)]
    turns = left - len(along)
    free = ([f"a uniform velocity along {', '.join(along)}"] if along else []) + (["a rotation"] if turns else [])
    raise ValueError(f"the velocity conditions leave the fluid {' and '.join(free)}: a steady flow is then not unique, since "
                     "such a motion has no viscous stress. Hold these components somewhere with prescribed_velocity (a "
                     "wall, an inflow or a symmetry plane); a traction does not hold a velocity")
