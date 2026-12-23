# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the 2D and 3D electrostatic solvers share: the capacitance route tolerance, the relative
permittivity scalar rule, and the conductor, ground and gauge inputs.

Package-private: galerkin.electrostatics and galerkin.electrostatics3d import these names so that
neither imports the other's private helpers. The code moved here unchanged from galerkin.electrostatics.
"""
from collections.abc import Mapping

import numpy as np

from .core.backend import is_live, namespace, require_float64, to_numpy
from .core.checks import real_value

ROUTE_TOLERANCE = 1e-10


def element_flux(size, cells, weights, basis, displacement):
    """``(flux, magnitude)`` per unknown: ``-int D . grad phi_i``, and the sum of the magnitudes it adds.

    It is ``K V`` integrated from the element fields, so it reads no stiffness. ``weights`` (T, points), ``basis``
    (T, points, m, d) and ``displacement`` (T, points, d)."""
    weighted = weights[..., None] * displacement
    flux, magnitude = np.zeros(size, dtype=weighted.dtype), np.zeros(size)
    np.add.at(flux, cells, -np.einsum("tpmd,tpd->tm", basis, weighted))
    np.add.at(magnitude, cells, np.einsum("tpmd,tpd->tm", abs(basis), abs(weighted)))
    return flux, magnitude


def check_charges(sets, residual, load, from_fields, magnitude):
    """Refuse a solve whose ``K V = residual + load`` is not the one of its element fields, ``from_fields``: on each
    conductor to ``ROUTE_TOLERANCE`` of the magnitudes summed there, the load's included, elsewhere to that part of the
    largest one. An error of the reactions that keeps the free residual and the charge balance shows here."""
    error, magnitude = residual + load - from_fields, magnitude + abs(load)
    largest = max(np.max(magnitude), np.finfo(float).tiny)
    floor = np.finfo(float).eps * largest       # a conductor in no field: its flux is the rounding of its potentials
    for name, (nodes, _) in sets.items():
        if not abs(np.sum(error[nodes])) <= ROUTE_TOLERANCE * max(np.sum(magnitude[nodes]), floor):
            raise ValueError(f"electrostatic solve failed the charge check: the charge of {name!r} and the flux of the "
                             "element fields disagree beyond 1e-10")
    if not np.max(abs(error)) <= ROUTE_TOLERANCE * largest:
        raise ValueError("electrostatic solve failed the charge check: K V and the flux of the element fields disagree "
                         "beyond 1e-10")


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
