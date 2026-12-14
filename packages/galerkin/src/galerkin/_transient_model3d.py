# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Transient 3D heat conduction with a temperature-dependent conductivity k(T) (package-private).

Backward Euler with the consistent P1 capacity, as ``galerkin._thermal3d._integrate``; k on each
tetrahedron's mean nodal temperature (``galerkin._conductivity_law.ConductivityLaw``). Every interval is solved
by Newton's method on the exact tangent M/dt + K(k) + (dk/dT / 4)(E T) x 1 + H from the previous
state, through the shared loop (``galerkin._heat_newton``). One reference temperature (the first
initial value) for the whole mesh; thermal contact and the coupled (Joule) step are not supported.
``galerkin._thermal3d.solve_transient_fields`` calls it; internal, consistent SI units.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _heat_newton
from ._heat_newton import HeatNewtonError, MaterialStateError
from .core.tets import tet_gradients

__all__ = ["integrate_model"]


def refuse_out_of_range(law, cells, prescribed, initial):
    """ValueError for a prescribed temperature outside the range of a model whose tetrahedron holds its node,
    or an initial temperature outside a model's range."""
    for name, region, model in law.models_with_cells():
        lo, hi = model.temperature_range
        nodes = np.unique(cells[region])
        for node in nodes[np.isin(nodes, list(prescribed))].tolist():
            value = float(prescribed[node])
            if not lo <= value <= hi:
                raise ValueError(f"prescribed_temperature {value!r} K at node {node} lies outside the range "
                                 f"[{lo!r}, {hi!r}] K of thermal conductivity model {name!r}")
    try:
        law.values(initial)
    except MaterialStateError as exc:
        raise ValueError(f"initial_temperature: {exc}") from None


def integrate_model(mesh, law, times, steps, initial, free, fixed, mass, robin, outward, ambient, load_at,
                    rate_fields):
    """The histories of a transient solve with the conductivity law ``law``.

    ``robin``, ``outward`` and ``ambient`` are the boundary system for the reference initial[0];
    ``load_at(midpoint)`` the nodal source load of an interval. Returns the fields of
    TransientHeat3DResult, with ``thermal_conductivity`` (S, M) and ``newton_residuals`` (one tuple per
    interval). A failed interval raises HeatNewtonError naming it.
    """
    n = mesh.num_nodes
    cells = np.asarray(mesh.tets)
    gradients, volumes = tet_gradients(mesh)
    unit = volumes[:, None, None] * np.einsum("tad,tbd->tab", gradients, gradients)      # (T, 4, 4)
    rows = np.repeat(cells, 4, axis=1).ravel()
    cols = np.tile(cells, (1, 4)).ravel()

    def assemble(local):
        return sp.coo_matrix((local.ravel(), (rows, cols)), shape=(n, n)).tocsr()

    reference = float(initial[0])
    robin = robin.tocsr()
    absolute_mass = abs(mass)

    def conduction(u):
        return assemble(law.values(u + reference)[:, None, None] * unit)

    def tangent_of(temperature):
        k = law.values(temperature)
        slope = law.slopes(temperature)
        flow = np.einsum("tab,tb->ta", unit, temperature[cells])
        return assemble(k[:, None, None] * unit + (slope / 4)[:, None, None] * flow[:, :, None] * np.ones((1, 1, 4)))

    temperature = np.empty((len(times), n))
    temperature[0] = initial
    conductivity = np.empty((len(times), len(cells)))
    conductivity[0] = law.values(initial)
    stored = np.empty(len(times))
    stored[0] = (mass @ initial).sum()
    if not np.isfinite(stored[0]):
        raise ValueError("initial stored heat exceeds floating-point range")
    histories = {name: np.empty((len(steps), n)) for name in rate_fields}
    newton_residuals = []
    shifted = initial - reference
    for i, dt in enumerate(steps):
        load = load_at(float(times[i] + dt / 2))
        rhs = load - outward + ambient
        if not np.all(np.isfinite(rhs)):
            raise ValueError(f"nonfinite heat load on interval {i}")
        previous = shifted.copy()
        base = (mass / dt + robin).tocsr()

        def residual_of(u):
            return mass @ ((u - previous) / dt) + conduction(u) @ u + robin @ u - rhs

        def scale_of(u):
            part = (absolute_mass @ np.abs((u - previous) / dt) + abs(conduction(u) + robin) @ np.abs(u)
                    + np.abs(rhs))
            return max(float(np.max(part)), np.finfo(float).tiny)

        def solve_increment(tangent, residual):
            out = np.zeros(n)
            if len(free):
                out[free] = splu((base + tangent)[free][:, free].tocsc()).solve(-residual[free])
            return out

        shifted, history = _heat_newton.newton(
            reference, previous, fixed, free, residual_of, solve_increment, scale_of, tangent_of=tangent_of,
            admissible=law.admissible, subject=f"nonlinear transient heat interval {i}",
            inadmissible=f"Newton step keeps a node outside a thermal conductivity model's range on interval {i}",
            error=HeatNewtonError, max_iterations=_heat_newton.MAX_ITERATIONS)
        newton_residuals.append(tuple(history))
        delta = shifted - previous
        stiffness = conduction(shifted) + robin
        storage = (mass @ delta) / dt
        residual = storage + stiffness @ shifted - rhs
        temperature[i + 1] = shifted + reference
        temperature[i + 1, fixed] = initial[fixed]
        conductivity[i + 1] = law.values(temperature[i + 1])
        stored[i + 1] = stored[i] + dt * storage.sum()
        convective = robin @ shifted - ambient
        if not all(np.all(np.isfinite(a)) for a in (temperature[i + 1], stored[i + 1], residual, convective)):
            raise ValueError(f"nonfinite transient heat solution on interval {i}")
        scale = scale_of(shifted)
        if len(free) and np.max(np.abs(residual[free])) > 1e-10 * scale:
            raise ValueError(f"transient heat solve failed the free residual tolerance on interval {i}")
        reaction = np.zeros(n)
        reaction[fixed] = residual[fixed]
        for name, values in zip(rate_fields, (load, outward, convective, reaction, storage, residual)):
            histories[name][i] = values
    for values in (times, temperature, stored, conductivity, *histories.values()):
        values.setflags(write=False)
    return dict(time=times, temperature=temperature, stored_heat=stored, **histories,
                thermal_conductivity=conductivity, newton_residuals=tuple(newton_residuals))
