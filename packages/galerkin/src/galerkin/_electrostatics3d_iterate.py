# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``solver="amg-pcg"`` of ``galerkin.electrostatics3d``: the free block by conjugate gradients with one V-cycle of
smoothed-aggregation AMG (the optional PyAMG, ``galerkin[amg]``) instead of a factorization.

Internal module, consistent units. A first solve to a relative residual of ``_spd_solve.CG_RTOL`` is followed by
corrections from the residual of the potential differences (``_potential_differences``), as the direct solve is, and the
potential stays the sum of two arrays. The answer is accepted when, in every part of the mesh that no element joins to
another, the last correction is at most ``ACCEPT`` of the part's largest increment and the free residual passes the
direct solve's own limit, after at most ``_spd_solve.CORRECTION_ROUNDS`` corrections. Otherwise the caller factors, or
refuses. The hierarchy is made once per set of held nodes and kept in the caller's cache.
"""
import numpy as np

from . import _spd_solve
from ._potential_differences import edge_differences, flux

SOLVERS = ("direct", "amg-pcg")
ACCEPT = 1e-12
RESIDUAL = 1e-10                        # of the largest flux of the node's part; electrostatics3d._solve too
TINY = np.finfo(float).tiny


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


def part_largest(sizes, parts):
    """The largest of ``sizes`` (one per node, none negative) per part of the mesh; ``parts`` numbers each node's."""
    count = int(parts.max()) + 1
    if count == 1:
        return np.array([np.max(sizes)])
    largest = np.zeros(count)
    np.maximum.at(largest, parts, sizes)
    return largest


def residual_excess(K, load, differences, residual, free, parts):
    """The largest free residual relative to the largest flux of its own part. A part far weaker than another, a tiny
    charge beside a conductor at 1 V, is then judged as it would be alone."""
    if not len(free):
        return 0.0
    # the size of the flux itself: smaller than |K| |V|, which grows with the permittivity whatever the flux
    scale = np.maximum(part_largest(flux(abs(K), abs(differences)) + abs(load), parts), TINY)
    return float(np.max(np.abs(residual[free]) / scale[parts[free]]))


def _setup(K, fixed, cache):
    """What one set of held nodes needs, kept in ``cache``; None when the block cannot be iterated on."""
    key = fixed.tobytes()
    if key not in cache:
        from . import _amg
        free = np.setdiff1d(np.arange(K.shape[0]), fixed)
        rows = K[free]
        A = rows[:, free].tocsr()
        diagonal = A.diagonal()
        if not _spd_solve.enterable(diagonal):
            cache[key] = None
        else:
            exponent = _spd_solve.exponent(float(diagonal.max()))
            A.data = np.ldexp(A.data, -exponent)
            apply, levels = _amg.preconditioner(A)
            cache[key] = free, A, A.diagonal(), exponent, apply, levels, rows[:, fixed].tocsr()
    return cache[key]


def loose(fixed, values, cache, rtol, most):
    """``(V, iterations)`` of ``K V = 0`` with the ``values`` at the nodes ``fixed`` (sorted), iterated to the relative residual ``rtol``
    with the hierarchy a solve left in ``cache``: for an estimate, not for a result. V is None without a hierarchy and when
    ``most`` iterations are not enough."""
    kept = cache.get(fixed.tobytes())
    if kept is None:
        return None, 0
    free, A, diagonal, exponent, apply, _levels, to_held = kept
    out = np.zeros(len(free) + len(fixed))
    out[fixed] = values
    right = -(to_held @ values)
    largest = float(np.max(np.abs(right), initial=0.0))
    if largest == 0.0:
        return out, 0
    shift = _spd_solve.exponent(largest)
    x, converged, used = _spd_solve.pcg(A, diagonal, np.ldexp(right, -shift), most, apply, rtol=rtol)
    out[free] = np.ldexp(x, shift - exponent)
    return (out if converged else None), used


def solve(K, load, held, cache, parts):
    """``(increment, correction, info)`` of ``K V = load`` with ``V = held`` ({(node,): value}); both arrays are None
    when the iteration is not accepted, and ``info["reason"]`` then says why. ``parts``: the connected
    part of the mesh each node belongs to, numbered from 0."""
    fixed = np.array(sorted(node for (node,) in held), dtype=int)
    first, correction = np.zeros(K.shape[0]), np.zeros(K.shape[0])
    first[fixed] = [held[(int(node),)] for node in fixed]
    info = {"path": "amg-pcg", "iterations": 0, "corrections": 0, "last_correction": None, "levels": None}

    def failed(reason):
        return None, None, {**info, "path": "direct-fallback", "reason": reason}
    if len(fixed) == K.shape[0]:         # every node is held: nothing to solve
        return first, correction, {**info, "last_correction": 0.0, "levels": 0, "unknowns": 0}
    kept = _setup(K, fixed, cache)
    if kept is None:
        return failed("its diagonal is not positive and in range")
    free, A, diagonal, exponent, apply, info["levels"], to_held = kept
    cap = _spd_solve.iteration_cap(len(free))
    info["unknowns"] = len(free)
    where = " of a separate part of the mesh" if parts.max() else ""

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
        # a part whose potential is zero throughout has a zero change too
        largest = np.maximum(part_largest(np.abs(first + correction), parts), TINY)
        info["last_correction"] = float(np.max(part_largest(np.abs(change), parts) / largest))
        if not np.isfinite(info["last_correction"]):
            return failed("a value is not finite")
        if info["last_correction"] <= ACCEPT:
            break
    else:
        return failed(f"its last correction was {info['last_correction']:.2g} of the largest potential difference"
                      f"{where}, above {ACCEPT:g}")
    excess = residual_excess(K, load, differences, flux(K, differences) - load, free, parts)
    if not excess <= RESIDUAL:
        return failed(f"its residual was {excess:.2g} of the largest flux{where}, above {RESIDUAL:g}")
    return first, correction, info
