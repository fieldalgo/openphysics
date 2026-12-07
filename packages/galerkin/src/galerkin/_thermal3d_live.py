# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Derivatives of steady 3D heat conduction with respect to its data (JAX or PyTorch inputs).

Internal: reached through ``thermal3d.solve_steady_heat_3d`` when a conductivity, heat source,
prescribed temperature, inward flux or convection value is a JAX or PyTorch array. The ordinary
NumPy solve on the numbers of those inputs gives every number and every check (residual, balance,
the iterative or direct path). One more solve then attaches the derivative, as the shape-derivative
path does (``_moving.solve_steady_heat_3d_moving``): the P1 system K(k) + H(h) and its load
b(Q, q, h T_ambient) are assembled in the inputs' library on the fixed mesh, and

    u = u0 + A^-1 (b - A r - A u0),   T = u + r,

with r a NumPy reference per equal-conductivity region (as the ordinary solve takes them), u0 the
ordinary solve's increment over it, and the Dirichlet values live. ``core.solve`` solves it by
SciPy's sparse LU and supplies the derivative by the adjoint. T equals the ordinary solve's
temperature up to rounding.
"""
from collections.abc import Mapping

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from .core import solve as core_solve
from .core.backend import is_live, lift, live_namespace, require_float64, scatter_add, to_numpy
from .core.sparse import CooMatrix
from .core.tets import tet_gradients
from ._thermal3d import (conductivity_regions, natural_faces, prescribed_nodes, reference_temperatures,
                         regional_references)

#: the inputs this path differentiates; the others of solve_steady_heat_3d are refused with live data
LIVE_INPUTS = ("thermal_conductivity", "heat_source_density", "prescribed_temperature", "inward_heat_flux",
               "convection")


def live_leaves(value):
    """The JAX or PyTorch arrays inside an input: itself, a region table's values, a pair's members."""
    if is_live(value):
        return [value]
    if isinstance(value, Mapping):
        return [leaf for v in value.values() for leaf in live_leaves(v)]
    if isinstance(value, (tuple, list)):
        return [leaf for v in value for leaf in live_leaves(v)]
    return []


def _numbers(value):
    """The input with each live leaf replaced by its NumPy numbers (a float for a scalar)."""
    if is_live(value):
        out = to_numpy(value)
        return float(out) if out.shape == () else out
    if isinstance(value, Mapping):
        return {k: _numbers(v) for k, v in value.items()}
    if isinstance(value, tuple):
        return tuple(_numbers(v) for v in value)
    if isinstance(value, list):
        return [_numbers(v) for v in value]
    return value


def _per_tet(xp, mesh, value, label):
    """(T,) live or lifted values from a scalar, a region table or a (T,) array."""
    if isinstance(value, Mapping):
        names = list(mesh.region_names)
        table = xp.stack([xp.reshape(lift(xp, value[name], xp.float64), ()) for name in names])
        return table[np.asarray(mesh.regions, dtype=int)]
    v = lift(xp, value, xp.float64)
    if tuple(getattr(v, "shape", ())) == ():
        return xp.ones(mesh.num_tets, dtype=xp.float64) * v
    if tuple(v.shape) != (mesh.num_tets,):
        raise ValueError(f"{label} must contain one value per tetrahedron")
    return v


def solve_steady_heat_3d_live(mesh, *, solve, thermal_conductivity, prescribed_temperature,
                              heat_source_density=None, inward_heat_flux=None, convection=None):
    """``thermal3d.solve_steady_heat_3d`` with derivatives with respect to its live data.

    ``solve`` is the ordinary NumPy solve (``thermal3d._solve_steady_heat_3d`` with its own
    arguments); it receives the numbers of every input and decides every check."""
    from .thermal3d import SteadyHeat3DResult

    source = 0.0 if heat_source_density is None else heat_source_density
    # a centroid callback is called once, at the NumPy centroids; its values may be live
    if callable(source) and not isinstance(source, Mapping):
        centroids = mesh.nodes[mesh.tets].mean(axis=1)
        centroids.flags.writeable = False
        source = source(centroids)
    inputs = dict(thermal_conductivity=thermal_conductivity, heat_source_density=source,
                  prescribed_temperature=prescribed_temperature, inward_heat_flux=inward_heat_flux,
                  convection=convection)
    leaves = [leaf for value in inputs.values() for leaf in live_leaves(value)]
    xp = live_namespace(*leaves)                 # JAX and PyTorch together: TypeError
    require_float64(xp, "solve_steady_heat_3d")
    for leaf in leaves:
        dtype = str(leaf.dtype).removeprefix("torch.")
        if dtype != "float64":
            raise TypeError(f"solve_steady_heat_3d: live inputs must be real float64, got {dtype}")
    numbers = {name: _numbers(value) for name, value in inputs.items()}
    base = solve(mesh, **numbers)

    n, tets = mesh.num_nodes, mesh.tets
    exterior = mesh.boundary_faces()
    prescribed = prescribed_nodes(mesh, exterior, numbers["prescribed_temperature"])
    samples = list(natural_faces(mesh, exterior, prescribed, numbers["inward_heat_flux"], numbers["convection"]))

    # references: as the ordinary solve, the first Dirichlet value (or convection ambient) of each component,
    # then each equal-conductivity region's own; regions it estimated take their mean in the base solve
    pairs = tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
    graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    count, labels = connected_components(graph, directed=False)
    offsets, _ = reference_temperatures(count, labels, prescribed, samples)
    base_temperature = np.asarray(base.temperature, dtype=float)
    refined = regional_references(conductivity_regions(n, tets, pairs, np.asarray(base.thermal_conductivity)),
                                  labels, offsets, prescribed, samples)
    if refined is not None:
        labels, offsets, _, estimated = refined
        if estimated.any():
            mean = np.bincount(labels, weights=base_temperature) / np.bincount(labels)
            offsets = offsets.copy()
            offsets[estimated] = mean[estimated]
    reference = offsets[labels]

    # the P1 system in the inputs' library
    gradients, volume = tet_gradients(mesh)
    k = _per_tet(xp, mesh, thermal_conductivity, "thermal_conductivity")
    Q = _per_tet(xp, mesh, source, "heat_source_density")
    shape = lift(xp, volume[:, None, None] * np.einsum("tad,tbd->tab", gradients, gradients))
    K = CooMatrix(np.repeat(tets, 4, axis=1).ravel(), np.tile(tets, (1, 4)).ravel(),
                  xp.reshape(k[:, None, None] * shape, (-1,)), (n, n))
    load = scatter_add(xp, n, tets.ravel(), xp.reshape((Q * lift(xp, volume) / 4.0)[:, None]
                                                       * xp.ones((1, 4), dtype=xp.float64), (-1,)))
    zero = xp.zeros(n, dtype=xp.float64)
    flux_load, convection_load = zero, zero
    rows, cols, entries = [], [], []
    # natural_faces yields one sample per tag, the flux tags first, each in its mapping's order
    tags = [tag for data in (inward_heat_flux, convection) for tag in (data or {})]
    for tag, (kind, faces, area, _) in zip(tags, samples):
        if kind == "inward_heat_flux":
            q = xp.reshape(lift(xp, inward_heat_flux[tag], xp.float64), ())
            flux_load = scatter_add(xp, n, faces.ravel(), xp.reshape(
                q * lift(xp, np.repeat(area / 3.0, 3)), (-1,)), base=flux_load)
            continue
        h, ambient = (xp.reshape(lift(xp, v, xp.float64), ()) for v in convection[tag])
        rows.append(np.repeat(faces, 3, axis=1).ravel())
        cols.append(np.tile(faces, (1, 3)).ravel())
        entries.append(h * lift(xp, (area[:, None, None] / 12 * (np.ones((3, 3)) + np.eye(3))).ravel()))
        convection_load = scatter_add(xp, n, faces.ravel(), xp.reshape(
            h * ambient * lift(xp, np.repeat(area / 3.0, 3)), (-1,)), base=convection_load)
    terms = [K]
    if rows:
        H = CooMatrix(np.concatenate(rows), np.concatenate(cols), xp.concat(entries), (n, n))
        terms.append(H)
    rhs = load + flux_load + convection_load
    # A r: K annihilates constants, so its part is the jumps of r between regions; H r directly
    jump = reference[K.cols] - reference[K.rows]
    crossing = np.flatnonzero(jump != 0)
    shifted = rhs - scatter_add(xp, n, K.rows[crossing], K.values[crossing] * lift(xp, jump[crossing]))
    if len(terms) > 1:
        shifted = shifted - terms[1].matvec(lift(xp, reference))
    u0 = lift(xp, base_temperature - reference)
    applied = K.matvec(u0) if len(terms) == 1 else K.matvec(u0) + terms[1].matvec(u0)
    fixed = {(int(node),): lift(xp, value, xp.float64) - float(base_temperature[int(node)])
             for node, value in prescribed_temperature.items()}
    delta = core_solve.solve_dirichlet(terms, shifted - applied, fixed)
    increment = u0 + delta
    temperature = increment + lift(xp, reference)

    stiffness_part = K.matvec(increment)
    if crossing.size:
        stiffness_part = stiffness_part + scatter_add(xp, n, K.rows[crossing],
                                                      K.values[crossing] * lift(xp, jump[crossing]))
    residual = stiffness_part - load - flux_load
    if len(terms) > 1:
        convective = terms[1].matvec(temperature) - convection_load
        residual = residual + convective
    else:
        convective = zero
    fixed_nodes = np.asarray(base.prescribed_node_ids, dtype=int)
    reaction = scatter_add(xp, n, fixed_nodes, residual[fixed_nodes])
    local = increment[tets] + lift(xp, reference[tets] - reference[tets[:, :1]])
    heat_flux = -k[:, None] * xp.sum(lift(xp, gradients) * local[:, :, None], axis=1)
    return SteadyHeat3DResult(temperature, heat_flux, load, reaction, residual, k, Q,
                              base.relative_conservation_residual, base.prescribed_node_ids, -flux_load,
                              convective, None)
