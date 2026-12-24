# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the solves of ``galerkin.electrostatics3d`` that share an ``ElectrostaticFactor3D`` leave behind, and the potentials that an
estimate of their mesh error takes from it.

Internal module, consistent units: not part of galerkin's public API."""
from weakref import WeakKeyDictionary

import numpy as np

from . import _electrostatics3d_iterate as iterate
from .core.solve import scipy_solve_dirichlet

#: What each ElectrostaticFactor3D holds (mesh, its nodes and tetrahedra, permittivity, geometry, stiffness, factors).
#: Kept here and not on the object: a caller who changed it would get wrong numbers without an error.
HELD = WeakKeyDictionary()


def held_nodes(conductors):
    """The sorted nodes of ``{name: node ids}``."""
    return np.unique(np.concatenate([np.asarray(nodes, dtype=int).ravel() for nodes in conductors.values()]))


def conductors_alone(shared_factor, conductors, *, rtol, iterations):
    """``({name: (N,) potential}, iterations used)`` with one conductor at 1 V and the others at 0 V, for an estimate of the
    errors of a solve that filled ``shared_factor``; ``conductors`` ``{name: node ids}`` are all that it held.

    What is at hand is used: the columns of a capacitance matrix, the factor (a solve without a correction), or the
    hierarchy of the iteration, which then goes to the relative residual ``rtol``, for all conductors together at most
    ``iterations`` times. The last one is 1 V less the others, as all of them at 1 V make no field. A conductor
    whose turn does not come is not in the answer."""
    shared, fixed = HELD[shared_factor], held_nodes(conductors)
    columns, factors, used = shared.get("alone", {}), shared.get("factors", {}), 0
    keys = {name: (fixed.tobytes(), held_nodes({name: nodes}).tobytes()) for name, nodes in conductors.items()}
    out = {name: columns[key] for name, key in keys.items() if key in columns}
    *missing, last = [name for name in conductors if name not in out] or [None]
    for name in missing:
        values = np.isin(fixed, conductors[name]).astype(float)
        if factors:
            K = shared["stiffness"]
            out[name] = scipy_solve_dirichlet(K, np.zeros(K.shape[0], dtype=K.dtype), {(int(n),): v for n, v in zip(fixed, values)},
                                              factor=True, cache=factors, spd=K.dtype.kind == "f")
        else:
            potential, more = iterate.loose(fixed, values, shared.get("hierarchies", {}), rtol, iterations - used)
            used += more
            if potential is None:
                return out, used
            out[name] = potential
    if last is not None:
        out[last] = 1.0 - sum(out.values())
    return out, used
