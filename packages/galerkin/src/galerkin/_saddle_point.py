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
