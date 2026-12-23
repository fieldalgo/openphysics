# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the 2D and 3D electrostatic solvers share: the capacitance route tolerance, the relative
permittivity scalar rule, the conductor, ground and gauge inputs, and the product of a stiffness and a potential
from potential differences.

Package-private: galerkin.electrostatics and galerkin.electrostatics3d import these names so that
neither imports the other's private helpers. The code moved here unchanged from galerkin.electrostatics.
"""
from collections.abc import Mapping

import numpy as np

from .core.backend import is_live, namespace, require_float64, to_numpy
from .core.checks import real_value

ROUTE_TOLERANCE = 1e-10


def is_index(key):
    return isinstance(key, (int, np.integer)) and not isinstance(key, (bool, np.bool_))


def permittivity_scalar(value, label):
    """One relative permittivity in the kernel convention (exp(+i omega t)): float, complex with
    Im <= 0, or a live float64 0-d array. The messages state the public exp(-i omega t) rule
    (Im >= 0), because the public functions convert each value once with to_kernel."""
    if is_live(value):
        xp = namespace(value)
        if xp.isdtype(value.dtype, "complex floating"):
            raise TypeError(f"{label}: a complex permittivity is computed on NumPy only; "
                            "a JAX or PyTorch permittivity must be real")
        if tuple(value.shape) != ():
            raise ValueError(f"{label} must be a scalar")
        numbers = to_numpy(value)
        if not np.isfinite(numbers) or not numbers > 0:
            raise ValueError(f"{label} must be a finite real scalar > 0")
        require_float64(xp, label)
        return xp.astype(value, xp.float64)
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{label} must not be a boolean")
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iufc" or not np.isfinite(a):
        raise ValueError(f"{label} must be a finite scalar with Re > 0 and Im >= 0")
    if a.dtype.kind == "c":
        c = complex(a)
        if not c.real > 0 or c.imag > 0:
            raise ValueError(f"{label} must have Re > 0 and Im >= 0 (exp(-i omega t): eps' (1 + i tan d) "
                             "is a loss)")
        return c
    f = float(a)
    if not f > 0:
        raise ValueError(f"{label} must be a finite scalar with Re > 0 and Im >= 0")
    return f


def node_set(nodes, n, label):
    idx = np.asarray(nodes)
    if not idx.size:
        raise ValueError(f"{label} has no mesh nodes")
    if idx.dtype.kind not in "iu" or idx.ndim > 1:
        raise ValueError(f"{label} must be a one-dimensional set of integer node indices")
    idx = np.unique(idx.reshape(-1))
    if idx.min() < 0 or idx.max() >= n:
        raise ValueError(f"{label} refers to nodes outside the mesh")
    return idx.astype(int)


def scalar_volts(value, label):
    v = real_value(value, label)
    if tuple(v.shape) != ():
        raise ValueError(f"{label} must be scalar volts")
    return v if is_live(v) else float(v)


def conductors(conductors, ground, n):
    """``{name: (sorted node ids, volts)}``: names for node sets, node ids for a Dirichlet mapping."""
    if not isinstance(conductors, Mapping):
        raise ValueError("conductors must map names to (node ids, volts) pairs "
                         "or node indices to volts")
    keys = list(conductors)
    sets = {}
    if keys and all(isinstance(k, str) for k in keys):
        for name, item in conductors.items():
            try:
                nodes, volts = item
            except (TypeError, ValueError):
                raise ValueError(f"conductor {name!r} must be a (node ids, volts) pair") from None
            sets[name] = (node_set(nodes, n, f"conductor {name!r}"),
                          scalar_volts(volts, f"conductor {name!r} potential"))
    elif keys and all(is_index(k) for k in keys):
        for node, volts in conductors.items():
            sets[int(node)] = (node_set([node], n, f"conductor node {int(node)}"),
                               scalar_volts(volts, f"conductor node {int(node)} potential"))
    elif keys:
        raise ValueError("conductors must be either all names with (node ids, volts) pairs "
                         "or all node indices with volts")
    if ground is not None:
        if "ground" in sets:
            raise ValueError("a conductor named 'ground' and the ground argument cannot both be given")
        sets["ground"] = (node_set(ground, n, "ground"), 0.0)
    seen = np.zeros(n, dtype=bool)
    for name, (nodes, _) in sets.items():
        if np.any(seen[nodes]):
            raise ValueError(f"conductor {name!r} shares mesh nodes with another conductor "
                             "or the ground; conductors must not touch")
        seen[nodes] = True
    return sets


def gauges(reference_potential, n):
    if reference_potential is None:
        return {}
    if not isinstance(reference_potential, Mapping):
        raise ValueError("reference_electric_potential must map node indices to scalar volts")
    out = {}
    for node, value in reference_potential.items():
        if not is_index(node) or not 0 <= node < n:
            raise ValueError("reference_electric_potential node indices must be integers within the mesh")
        out[int(node)] = scalar_volts(value, "reference_electric_potential")
    return out


def edge_differences(K, potential):
    """``potential[j] - potential[i]`` for every stored entry (i, j) of the CSR matrix ``K``."""
    return potential[K.indices] - np.repeat(potential, np.diff(K.indptr))


def flux(K, differences):
    """``K V`` from ``edge_differences(K, V)``: ``sum_j K_ij (V_j - V_i)``, as every row of ``K`` sums to zero.

    ``K @ V`` subtracts two numbers of the size ``eps |V|`` where the permittivity is large, and keeps their
    rounding, ``eps`` times larger than that of the flux itself.
    """
    products = type(K)((K.data * differences, K.indices, K.indptr), shape=K.shape)
    return products @ np.ones(K.shape[1])
