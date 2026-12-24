# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The correction of a harmonic solution whose factor is that of a slightly different operator.

The rounding of assembled matrices moves the resonances of a slender body. Beside one, the factor then answers one mode wrongly
by a factor that repeated refinement removes slowly or not at all, and all others rightly: a few steps of GMRES with the factor
as its preconditioner find that mode and the correction.
"""
import numpy as np

__all__ = []

_STEPS = 12
_TOLERANCE = 1e-6
#: a solution is returned as solved when the correction that it still asks for is at most this, relative
UNCORRECTED = 1e-8
#: a corrected solution has settled at this, and is refused when rounding can still move it by more than UNRESOLVED
SETTLED, UNRESOLVED = 1e-12, 1e-6
_CORRECTIONS = 8


def corrected(y, solve, unbalanced, operator, sizes, moved):
    """``(solution, what rounding can still move it by)``; the solution is ``y`` itself, and 0, when it needs no correction.

    solve(r): the factor's solution; unbalanced(y): the residual, computed without the rounding of the assembled matrices;
    operator(v): the same at v without the loads; sizes(d, y): the largest part of d relative to y; moved(y): how far the
    rounding of ``unbalanced`` itself can move y. Beside an undamped resonance the residual of the assembled system is small
    whatever the solution: its rounding moves the resonance."""
    step = solve(unbalanced(y))
    if sizes(step, y) <= UNCORRECTED:
        return y, 0.0
    for _ in range(_CORRECTIONS):
        step = correction(lambda v: solve(operator(v)), step)
        y = y - step
        size = sizes(step, y)
        if not size > SETTLED:
            break
        step = solve(unbalanced(y))
    return y, size + moved(y)


def correction(operator, step):
    """d with operator(d) = step to a relative 1e-6. operator(v): the factor's solution for the exact operator applied to v,
    close to v itself except for the modes beside the frequency."""
    size = np.linalg.norm(step)
    if not size > 0 or not np.isfinite(size):
        return step
    basis = [step / size]
    h = np.zeros((_STEPS + 1, _STEPS), dtype=step.dtype)
    for j in range(_STEPS):
        image = operator(basis[j])
        for _ in range(2):                                      # orthogonalized twice
            for i, vector in enumerate(basis):
                part = np.vdot(vector, image)
                h[i, j] += part
                image = image - part * vector
        h[j + 1, j] = np.linalg.norm(image)
        target = np.zeros(j + 2, dtype=step.dtype)
        target[0] = size
        block = h[:j + 2, :j + 1]
        weights = np.linalg.lstsq(block, target, rcond=None)[0]
        if not np.linalg.norm(block @ weights - target) > _TOLERANCE * size or not abs(h[j + 1, j]) > 0:
            break
        basis.append(image / h[j + 1, j])
    return sum(weight * vector for weight, vector in zip(weights, basis))
