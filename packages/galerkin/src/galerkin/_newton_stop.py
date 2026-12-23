# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""When a Newton iteration of a solid has converged although its residual cannot reach the tolerance.

Displacements are stored to about eps of themselves, so the internal forces carry about eps |K| |u| whatever is done.
In a slender body that is more than 1e-10 of the loads: the residual stops there while the displacement is already
right to many digits. A residual that has stalled at this level is therefore judged by the Newton correction it
still asks for, which measures the error of the displacement. A residual that has stalled above it is not converged,
and neither is one that merely fell slowly: near a limit load Newton's method gains a factor of four a step or less.
"""
import numpy as np
from scipy.sparse.linalg import splu

from . import _elasticity3d

__all__ = []

#: a residual has stalled after this many accepted steps in a row that did not halve it
SLOW_STEPS = 3
#: the free residual norm that rounding explains, in units of eps || |K| |u| ||
ROUNDING_RESIDUAL = 16 * np.finfo(float).eps
#: the largest correction accepted: of the largest displacement, and of the largest strain among similar elements
CORRECTION_ACCEPTED = np.array([1e-6, 1e-4])


class StalledResidual:
    """The judgement for one mesh; ``linear`` is its straight-sided vertex mesh."""

    def __init__(self, linear, free):
        self.linear, self.free = linear, free
        self.similar = self.gradients = None

    def accepted(self, tangent, residual, u):
        """The sizes of the correction ``residual`` still asks for at ``u``, or None when it is not converged there.

        tangent: the whole tangent (3N, 3N) at u; residual: (3N,) internal minus applied force."""
        free = self.free
        floor = np.linalg.norm((abs(tangent) @ np.abs(u))[free])
        if not np.linalg.norm(residual[free]) <= ROUNDING_RESIDUAL * floor:
            return None
        try:
            step = splu(tangent[free][:, free].tocsc()).solve(residual[free])
        except RuntimeError:
            return None
        if not np.all(np.isfinite(step)):
            return None
        if self.similar is None:
            self.gradients, volumes = _elasticity3d.element_geometry(self.linear)
            bodies = _elasticity3d.solid_components(self.linear)[1][self.linear.tets[:, 0]]
            self.similar = _elasticity3d.similar_elements(volumes, self.linear.regions, bodies)
        change = np.zeros(len(u))
        change[free] = step
        sizes = _elasticity3d.correction_sizes(
            change.reshape(-1, 3), u.reshape(-1, 3), np.max(np.abs(u)), self.linear.tets, self.similar,
            lambda part, values: np.einsum("tai,taj->tij", values[:, 1:], self.gradients[part, 1:]))
        return tuple(float(v) for v in sizes) if np.all(sizes <= CORRECTION_ACCEPTED) else None


def slow_steps(history):
    """How many of the last steps in ``history`` (residual norms) did not halve the residual, counted back."""
    count = 0
    for after, before in zip(reversed(history), reversed(history[:-1])):
        if after <= 0.5 * before:
            break
        count += 1
    return count
