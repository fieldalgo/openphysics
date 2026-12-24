# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady 3D heat conduction with a temperature-dependent conductivity k(T) (package-private).

k is evaluated on each tetrahedron's mean nodal temperature (``galerkin._conductivity_law.ConductivityLaw``);
Newton's method on the exact tangent of that discretization, K(k) + (dk/dT / 4)(E T) x 1 per
tetrahedron (E the stiffness of k = 1), solves it through the shared loop
(``galerkin._heat_newton``), together with nonlinear face terms (surface radiation, natural
convection) when given. Direct sparse solves only. ``galerkin.thermal3d`` calls it; internal,
consistent SI units.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _heat_newton
from ._heat_newton import MaterialStateError
from ._thermal3d import boundary_system
from .core.tets import tet_gradients

__all__ = ["solve_steady_model"]


def _tangent_factor(factor, matrix):
    """``factor(matrix)`` (SciPy's ``splu``) of the free block of a tangent whose values are not symmetric but whose
    pattern is: a symmetric minimum-degree ordering, the diagonal taken as the pivot unless it is below a tenth of the
    largest entry of its column. The default ordering fills such a matrix half as much again. An exactly singular
    matrix goes to the default ordering, which decides."""
    try:
        return factor(matrix, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.1, options={"SymmetricMode": True})
    except RuntimeError:
        return factor(matrix)


def solve_steady_model(mesh, law, faces, *, load, prescribed, samples, labels, offsets, anchored, balance_tolerance,
                       residual_tolerance, error, own_faces=True):
    """The steady solve with a conductivity law ``law`` and nonlinear ``faces`` (or None).

    Returns (temperature, heat_flux, k, reaction, residual, outward, convective, radiative,
    balance_error, fixed, newton_residuals). The first iterate is the linear solve with k at the
    start temperature T_s (the mean of the prescribed temperatures, or of the components' reference
    temperatures without any), with ``faces`` linearized as their own solves start. A prescribed
    temperature outside the range of a model whose tetrahedron holds its node, or a T_s outside a
    model's range, is refused (ValueError); a failed Newton solve raises ``error``. ``own_faces``: whether
    every face term acts on its own face alone, which keeps the tangent's pattern that of the mesh; the
    radiation exchanged in an enclosure does not.
    """
    n = mesh.num_nodes
    offsets, anchored = offsets.copy(), anchored.copy()
    if faces is not None:
        for face, eps, ambient in zip(faces.faces, faces.emissivity[:, 0], faces.ambient[:, 0]):
            component = labels[face[0]]
            if eps > 0 and not anchored[component]:
                offsets[component], anchored[component] = ambient, True
    if not anchored.all():
        raise ValueError("each connected component of the mesh needs a Dirichlet node, positive convection or "
                         f"positive radiation; components {np.flatnonzero(~anchored).tolist()} have none")
    cells = np.asarray(mesh.tets)
    for name, region, model in law.models_with_cells():
        lo, hi = model.temperature_range
        nodes = np.unique(cells[region])
        for node in nodes[np.isin(nodes, list(prescribed))].tolist():
            value = float(prescribed[node])
            if not lo <= value <= hi:
                raise ValueError(f"prescribed_temperature {value!r} K at node {node} lies outside the range "
                                 f"[{lo!r}, {hi!r}] K of thermal conductivity model {name!r}")
    values = [float(v) for v in prescribed.values()] or [float(v) for v in offsets]
    start_temperature = float(np.mean(values))
    try:
        k_start = law.values(np.full(n, start_temperature))
    except MaterialStateError as exc:
        raise ValueError(f"the start temperature {start_temperature!r} K (the mean of the prescribed temperatures, "
                         f"or of the reference temperatures without any) is outside a model's range: {exc}") from None
    gradients, volumes = tet_gradients(mesh)
    unit = volumes[:, None, None] * np.einsum("tad,tbd->tab", gradients, gradients)      # (T, 4, 4)
    rows = np.repeat(cells, 4, axis=1).ravel()
    cols = np.tile(cells, (1, 4)).ravel()

    def assemble(local):
        return sp.coo_matrix((local.ravel(), (rows, cols)), shape=(n, n)).tocsr()

    def conduction(k):
        return assemble(k[:, None, None] * unit)

    robin, outward, ambient = boundary_system(samples, labels, offsets)
    robin = robin.tocsr()
    node_offsets = offsets[labels]
    rhs = load - outward + ambient
    fixed = np.array(sorted(prescribed), dtype=int)
    free = np.setdiff1d(np.arange(n), fixed)
    start = np.zeros(n)
    start[fixed] = [prescribed[node] - node_offsets[node] for node in fixed]

    def solve_free(matrix, right):
        out = np.zeros(n)
        if len(free):
            block = matrix[free][:, free].tocsc()
            out[free] = (_tangent_factor(splu, block) if own_faces else splu(block)).solve(right[free])
        return out

    first_matrix = conduction(k_start) + robin
    first_rhs = rhs.copy()
    if faces is not None:
        linear_matrix, linear_load = faces.linearized()
        first_matrix = first_matrix + linear_matrix
        first_rhs = first_rhs + linear_load - linear_matrix @ node_offsets
    if not (np.all(np.isfinite(first_matrix.data)) and np.all(np.isfinite(first_rhs))):
        raise ValueError("assembled heat system exceeds floating-point range")
    try:
        increment = start + solve_free(first_matrix.tocsr(), first_rhs - first_matrix @ start)
    except (RuntimeError, ValueError) as exc:
        raise ValueError("singular or ill-conditioned constrained heat system") from exc

    def residual_of(u):
        r = conduction(law.values(u + node_offsets)) @ u + robin @ u - rhs
        return r if faces is None else r + faces.outward(u + node_offsets)

    def scale_of(u):
        part = abs(conduction(law.values(u + node_offsets)) + robin) @ np.abs(u) + np.abs(rhs)
        if faces is not None:
            part = part + faces.magnitude(u + node_offsets)
        return max(float(np.max(part)), np.finfo(float).tiny)

    def tangent_of(temperature):
        k = law.values(temperature)
        slope = law.slopes(temperature)
        flow = np.einsum("tab,tb->ta", unit, temperature[cells])
        local = k[:, None, None] * unit + (slope / 4)[:, None, None] * flow[:, :, None] * np.ones((1, 1, 4))
        tangent = assemble(local)
        return tangent if faces is None else tangent + faces.tangent(temperature)

    def solve_increment(tangent, residual):
        return solve_free((robin + tangent).tocsr(), -residual)

    def admissible(temperature):
        return law.admissible(temperature) and (faces is None or bool(np.all(temperature[faces.nodes] > 0)))

    nodes = 0 if faces is None else len(faces.nodes)
    subject = "nonlinear heat solve" if faces is None else "nonlinear heat solve with nonlinear faces"
    inadmissible = ("Newton step keeps a node outside a thermal conductivity model's range"
                    + (" or a radiating node at a nonpositive temperature" if nodes else ""))
    increment, history = _heat_newton.newton(node_offsets, increment, fixed, free, residual_of, solve_increment,
                                             scale_of, tangent_of=tangent_of, admissible=admissible, subject=subject,
                                             inadmissible=inadmissible, error=error,
                                             max_iterations=_heat_newton.MAX_ITERATIONS,
                                             softened=law.softened)
    temperature = increment + node_offsets
    temperature[fixed] = [prescribed[node] for node in fixed]
    k = law.values(temperature)
    stiffness = conduction(k)
    radiative = None if faces is None else faces.outward(temperature)
    residual = stiffness @ increment + robin @ increment - rhs + (0 if radiative is None else radiative)
    if not (np.all(np.isfinite(temperature)) and np.all(np.isfinite(residual))):
        raise ValueError("nonfinite heat solution or residual")
    scale = scale_of(increment)
    if len(free) and np.linalg.norm(residual[free], np.inf) > residual_tolerance * scale:
        raise ValueError("heat solve failed the normalized free residual tolerance")
    reaction = np.zeros(n)
    reaction[fixed] = residual[fixed]
    convective = robin @ increment - ambient
    rates = [load, reaction, -outward, -convective] + ([] if radiative is None else [-radiative])
    magnitude = 0.0 if faces is None else float(faces.magnitude(temperature).sum())
    balance_scale = max(sum(float(np.abs(rate).sum()) for rate in rates) + magnitude, np.finfo(float).tiny)
    balance_error = abs(sum(float(rate.sum()) for rate in rates)) / balance_scale
    if not np.isfinite(balance_error) or balance_error > balance_tolerance:
        raise ValueError("heat solve failed the normalized heat balance tolerance")
    local = increment[cells] + (node_offsets[cells] - node_offsets[cells[:, :1]])
    flux = -k[:, None] * np.einsum("tnd,tn->td", gradients, local)
    return (temperature, flux, k, reaction, residual, outward, convective, radiative, balance_error, fixed,
            tuple(history))
