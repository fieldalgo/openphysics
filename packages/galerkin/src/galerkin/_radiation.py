# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Surface radiation to the surroundings on 2D P1 heat meshes (package-private).

The outward radiative heat flux of a grey surface that sees only its surroundings is
q = emissivity * sigma * (T**4 - T_ambient**4), with sigma the Stefan-Boltzmann constant
(scipy.constants.Stefan_Boltzmann) and absolute temperatures in K. There is no view factor
between surfaces, no participating medium and no spectral dependence. ``radiation`` maps
boundary edge tags to (emissivity, ambient_temperature) pairs, each a scalar or a
callback(position, outward_normal) -> (Q,), with 0 <= emissivity <= 1 and an ambient
temperature > 0 K.

The term is nonlinear; ``newton`` solves the heat equations with it by Newton's method on
the exact tangent 4 * emissivity * sigma * T**3. ``galerkin.thermal`` and
``galerkin.transient_heat`` call it; internal, consistent SI units.
"""
from collections.abc import Mapping

import numpy as np
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.sparse import coo_array

from ._heat_newton import (  # noqa: F401 (re-exported)
    MAX_HALVINGS,
    STAGNATION_ACCEPT,
    HeatNewtonError,
)
from ._heat_newton import newton as _newton
from .core.boundary import scalar_boundary_geometry
from .core.checks import real_array

__all__ = ["SIGMA", "RadiationNewtonError", "SurfaceRadiation", "surface_radiation", "newton",
           "refuse_nonpositive"]

MAX_ITERATIONS = 50


class RadiationNewtonError(HeatNewtonError):
    """No successful result; the Newton residuals and the failed state are retained.

    A ``galerkin._heat_newton.HeatNewtonError`` (the form of
    galerkin.temperature_joule_heating.JouleConvergenceError): ``reason`` is the message, ``history``
    the normalized free residuals of the completed iterates in order (the first is that of the
    initial field, each divided by its own iterate's scale) and ``last_temperature`` a read-only
    copy of the failed iterate's nodal temperature in K (the keyword ``temperature``).
    """


class SurfaceRadiation:
    """Sampled radiating edges: (E,2) nodes, (4,2) shapes, (E,4) measure weights, emissivity, ambient.

    ``outward(T)`` is the (N,) consistent nodal outward rate of q(T) for the absolute nodal
    temperature T; ``tangent(T)`` its exact derivative (a SciPy CSR array); ``linearized()``
    the Robin pair (matrix, load) of the tangent at the ambient temperature, h_rad =
    4 * emissivity * sigma * T_ambient**3, with q ~ h_rad * (T - T_ambient).
    """

    def __init__(self, n, edges, shape, weights, emissivity, ambient):
        self.n, self.edges, self.shape = n, edges, shape
        self.weights, self.emissivity, self.ambient = weights, emissivity, ambient
        self.nodes = np.unique(edges)
        self.active = bool(np.any(emissivity > 0))
        self._rows = np.repeat(edges, 2, axis=1).ravel()
        self._cols = np.tile(edges, (1, 2)).ravel()

    def _at_points(self, T):
        return np.einsum("qa,ea->eq", self.shape, np.asarray(T)[self.edges])

    def _vector(self, density):
        local = np.einsum("eq,qa,eq->ea", self.weights, self.shape, density)
        return np.bincount(self.edges.ravel(), local.ravel(), minlength=self.n)

    def _matrix(self, density):
        local = np.einsum("eq,qa,qb,eq->eab", self.weights, self.shape, self.shape, density)
        return coo_array((local.ravel(), (self._rows, self._cols)), shape=(self.n, self.n)).tocsr()

    def flux(self, T):
        """(E,4) outward W/m^2 at the edge quadrature points."""
        surface = self._at_points(T)
        return self.emissivity*SIGMA*(surface**4-self.ambient**4)

    def outward(self, T):
        return self._vector(self.flux(T))

    def magnitude(self, T):
        """(N,) nodal integral of the two parts' magnitudes, a scale for the balance checks."""
        surface = self._at_points(T)
        return self._vector(self.emissivity*SIGMA*(surface**4+self.ambient**4))

    def tangent(self, T):
        return self._matrix(4*self.emissivity*SIGMA*self._at_points(T)**3)

    def linearized(self):
        h = 4*self.emissivity*SIGMA*self.ambient**3
        return self._matrix(h), self._vector(h*self.ambient)


def _pair(condition, tag):
    if not isinstance(condition, (tuple, list)) or len(condition) != 2:
        raise ValueError(f"radiation[{tag!r}] must be a pair (emissivity, ambient_temperature)")
    return condition


def surface_radiation(mesh, p, t, prescribed, radiation, measure):
    """The validated ``SurfaceRadiation`` of the ``radiation`` mapping, or None.

    Edges are validated as the convection edges are (exterior, one owner, no duplicates
    within the mapping, not between two prescribed nodes) before any callback runs. Values
    are NumPy only: a JAX or PyTorch value is refused (TypeError). In axisymmetric
    coordinates the weights carry 2*pi*r and a nonzero emissivity on a symmetry-axis edge
    is refused.
    """
    if radiation is None:
        return None
    if not isinstance(radiation, Mapping):
        raise ValueError("radiation must map boundary edge tags to (emissivity, ambient_temperature) pairs")
    for tag, condition in radiation.items():
        _pair(condition, tag)
    geometry = scalar_boundary_geometry(mesh, p, t, prescribed, None, radiation, convection_name="radiation")
    edges_all, weights_all, eps_all, ambient_all = [], [], [], []
    shape = None
    for _kind, tag, edges, points, normal, shape, weights in geometry:
        count = (len(edges), shape.shape[0])

        def evaluate(value, name):
            if callable(value):
                out = real_array(value(points.copy(), normal.copy()), name)
                if out.shape != (count[0]*count[1],):
                    raise ValueError(f"{name} callback must return exactly shape (Q,)")
                return out.reshape(count)
            out = real_array(value, name)
            if out.shape != ():
                raise ValueError(f"{name} constant must be scalar")
            return np.full(count, float(out))
        emissivity_value, ambient_value = _pair(radiation[tag], tag)
        emissivity = evaluate(emissivity_value, f"radiation[{tag!r}] emissivity")
        ambient = evaluate(ambient_value, f"radiation[{tag!r}] ambient_temperature")
        if np.any(emissivity < 0) or np.any(emissivity > 1):
            raise ValueError(f"radiation[{tag!r}] emissivity must lie in [0, 1]")
        if np.any(ambient <= 0):
            raise ValueError(f"radiation[{tag!r}] ambient_temperature must be an absolute temperature > 0 K")
        if measure.axisymmetric:
            radius = measure.nodes[edges, 0]
            on_axis = np.all(radius == 0, axis=1)
            if np.any(emissivity[on_axis] != 0):
                raise ValueError("a nonzero radiation emissivity on the symmetry axis is not permitted "
                                 f"(radiation tag {tag!r})")
            weights = weights*2*np.pi*np.einsum("qa,ea->eq", shape, radius)
        edges_all.append(edges)
        weights_all.append(weights)
        eps_all.append(emissivity)
        ambient_all.append(ambient)
    if not edges_all:
        return None
    return SurfaceRadiation(len(p), np.concatenate(edges_all).astype(int), shape, np.concatenate(weights_all),
                            np.concatenate(eps_all), np.concatenate(ambient_all))


def refuse_nonpositive(temperature, nodes, what):
    """ValueError when a radiating node's absolute temperature is not positive."""
    values = np.asarray(temperature)[nodes]
    if np.any(~(values > 0)):
        raise ValueError(f"radiation needs absolute temperatures > 0 K on radiating nodes; {what} gives "
                         f"{float(np.min(values))!r} K")


def newton(radiation, offsets, increment, fixed, free, residual_of, solve_increment, scale_of):
    """Newton's method for an increment u with absolute temperature u + offsets.

    ``residual_of(u)`` is the full (N,) residual including ``radiation.outward``;
    ``solve_increment(tangent, r)`` returns the correction d with (A + tangent) d = -r on the
    free nodes and d = 0 on ``fixed``; ``scale_of(u)`` the (positive) residual scale. Steps that
    would make a radiating node's temperature nonpositive are halved. Returns (u, history):
    the largest free residual of every iterate divided by the scale of the converged one (one
    common scale, so the history shows the order of convergence), or raises
    RadiationNewtonError with the residuals normalized at each iterate. The loop and its
    convergence judgment are ``galerkin._heat_newton.newton``'s.
    """
    return _newton(offsets, increment, fixed, free, residual_of, solve_increment, scale_of,
                   tangent_of=radiation.tangent, admissible=lambda trial: bool(np.all(trial[radiation.nodes] > 0)),
                   subject="radiating heat solve",
                   inadmissible="Newton step keeps a radiating node at a nonpositive temperature",
                   error=RadiationNewtonError, max_iterations=MAX_ITERATIONS)
