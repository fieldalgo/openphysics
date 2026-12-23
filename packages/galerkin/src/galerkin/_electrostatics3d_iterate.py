# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``solver="amg-pcg"`` of ``galerkin.electrostatics3d``: the free block by conjugate gradients with one V-cycle of
smoothed-aggregation AMG (the optional PyAMG, ``galerkin[amg]``) instead of a factorization.

Internal module, consistent units. A first solve to a relative residual of ``_spd_solve.CG_RTOL`` is followed by
corrections from the residual of the potential differences (``_potential_differences``), as the direct solve is, and the
potential stays the sum of two arrays. The answer is accepted when the last correction is at most ``ACCEPT`` of the
largest increment and the free residual passes the direct solve's own limit, after at most
``_spd_solve.CORRECTION_ROUNDS`` corrections. Otherwise the caller factors, or refuses. The hierarchy is made once per
set of held nodes and kept in the caller's cache.
"""
import numpy as np

from . import _spd_solve
from ._potential_differences import edge_differences, flux

SOLVERS = ("direct", "amg-pcg")
ACCEPT = 1e-12
RESIDUAL = 1e-10                        # of the largest flux, as in electrostatics3d._solve


def require(solver, direct_fallback):
    """Check the two arguments of a public call; the PyAMG import error names the extra."""
    if solver not in SOLVERS:
        raise ValueError(f'solver must be "direct" or "amg-pcg", got {solver!r}')
    if not isinstance(direct_fallback, bool):
        raise TypeError("direct_fallback must be True or False")
    if solver == "direct":
        if not direct_fallback:
            raise ValueError('direct_fallback=False belongs to solver="amg-pcg": the direct solve is a factorization')
        return
    from . import _amg
    _amg.require('solver="amg-pcg"')


def _setup(K, fixed, cache):
    """What one set of held nodes needs, kept in ``cache``; None when the block cannot be iterated on."""
    key = fixed.tobytes()
    if key not in cache:
        from . import _amg
        free = np.setdiff1d(np.arange(K.shape[0]), fixed)
        rows = K[free]
        A = rows[:, free].tocsr()
        diagonal = A.diagonal()
        if not len(free) or not _spd_solve.enterable(diagonal):
            cache[key] = None
        else:
            exponent = _spd_solve.exponent(float(diagonal.max()))
            A.data = np.ldexp(A.data, -exponent)
            apply, levels = _amg.preconditioner(A)
            cache[key] = free, A, A.diagonal(), exponent, apply, levels, rows[:, fixed].tocsr()
    return cache[key]


def solve(K, load, held, cache):
    """``(increment, correction, info)`` of ``K V = load`` with ``V = held`` ({(node,): value}); both arrays are None
    when the iteration is not accepted, and ``info["reason"]`` then says why."""
    fixed = np.array(sorted(node for (node,) in held), dtype=int)
    first, correction = np.zeros(K.shape[0]), np.zeros(K.shape[0])
    first[fixed] = [held[(int(node),)] for node in fixed]
    info = {"path": "amg-pcg", "iterations": 0, "corrections": 0, "last_correction": None, "levels": None}

    def failed(reason):
        return None, None, {**info, "path": "direct-fallback", "reason": reason}
    kept = _setup(K, fixed, cache)
    if kept is None:
        return failed("its diagonal is not positive and in range")
    free, A, diagonal, exponent, apply, info["levels"], to_held = kept
    cap = _spd_solve.iteration_cap(len(free))
    info["unknowns"] = len(free)

    def step(right):
        """The free values of one solve, or None; the iterations count against the cap of the whole call."""
        largest = float(np.max(np.abs(right)))
        if largest == 0.0:
            return np.zeros(len(free))
        if not np.isfinite(largest):
            return None
        shift = _spd_solve.exponent(largest)
        x, converged, used = _spd_solve.pcg(A, diagonal, np.ldexp(right, -shift), cap - info["iterations"], apply)
        info["iterations"] += used
        return np.ldexp(x, shift - exponent) if converged else None

    first_free = step(load[free] - to_held @ first[fixed])
    if first_free is None:
        return failed(f"it did not converge in {info['iterations']:,} iterations")
    first[free] = first_free
    differences = edge_differences(K, first)
    for _ in range(_spd_solve.CORRECTION_ROUNDS):
        change = np.zeros_like(first)
        solved = step((load - flux(K, differences))[free])
        if solved is None:
            return failed(f"a correction did not converge in {info['iterations']:,} iterations")
        change[free] = solved
        correction += change
        info["corrections"] += 1
        differences = differences + edge_differences(K, change)
        largest = float(np.max(np.abs(first + correction)))
        info["last_correction"] = float(np.max(np.abs(change))) / largest if largest > 0 else 0.0
        if not np.isfinite(info["last_correction"]):
            return failed("a value is not finite")
        if info["last_correction"] <= ACCEPT:
            break
    else:
        return failed(f"its last correction was {info['last_correction']:.2g} of the largest potential difference, "
                      f"above {ACCEPT:g}")
    residual = np.abs(flux(K, differences) - load)[free]
    scale = max(float(np.max(flux(abs(K), abs(differences)) + abs(load))), np.finfo(float).tiny)
    if not np.max(residual) <= RESIDUAL * scale:
        return failed(f"its residual was {np.max(residual) / scale:.2g} of the largest flux, above {RESIDUAL:g}")
    return first, correction, info
