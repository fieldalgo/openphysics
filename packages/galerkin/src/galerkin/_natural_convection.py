# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Natural convection with a temperature-dependent coefficient on 2D P1 heat meshes (package-private).

Boundary edges of a tag lose q = h0 |T - T_ambient|^n (T - T_ambient): a convection coefficient
h(T) = h0 |T - T_ambient|^n, by default n = 1/4 (laminar natural convection). ``natural_convection``
maps boundary edge tags to (h0, ambient_temperature) or (h0, ambient_temperature, n): h0 and the
ambient are scalars or callbacks(position, outward_normal) -> (Q,), as radiation's pair; n is a
constant. The edges, the four-point Gauss rule and the axisymmetric 2 pi r weight are those of
``galerkin._radiation.surface_radiation``.

``NaturalConvection2D`` has the interface of ``galerkin._radiation.SurfaceRadiation`` (outward,
magnitude, tangent, linearized, nodes, edges, emissivity, ambient, active) and a ``newton`` method:
the shared ``galerkin._heat_newton`` loop with ``HeatNewtonError``, through
``galerkin._natural_convection3d.newton``, which only reads ``nodes`` and ``tangent``.
``NonlinearEdges`` sums radiation and natural convection for one Newton solve.
"""
from collections.abc import Mapping

import numpy as np
from scipy.sparse import coo_array

from ._natural_convection3d import DEFAULT_EXPONENT, START_DIFFERENCE
from ._natural_convection3d import newton as _newton
from .core.boundary import scalar_boundary_geometry
from .core.checks import finite_scalar, real_array

__all__ = ["NaturalConvection2D", "NonlinearEdges", "natural_convection_2d"]


class _Edges:
    """Edge quadrature shared by the 2D terms: (E,2) edges, (Q,2) shape, (E,Q) weights."""

    def _init_edges(self, n, edges, shape, weights):
        self.n, self.edges, self.shape, self.weights = n, edges, shape, weights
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


class NaturalConvection2D(_Edges):
    """Convecting edges with h(T) = h0 |T - T_ambient|^n; h0 and ambient (E,Q), n (E,1).

    ``emissivity`` holds h0 (a positive value anchors a component, as a positive emissivity
    does); ``nodes`` is empty, so no Newton step is halved for this term.
    """

    def __init__(self, n, edges, shape, weights, h0, ambient, exponent, start_difference):
        self._init_edges(n, edges, shape, weights)
        self.emissivity, self.ambient, self.exponent = h0, ambient, exponent
        self.start_difference = float(start_difference)
        self.nodes = np.zeros(0, dtype=int)
        self.active = bool(np.any(h0 > 0))

    def _coefficient(self, T):
        return self.emissivity * np.abs(self._at_points(T) - self.ambient) ** self.exponent

    def outward(self, T):
        return self._vector(self._coefficient(T) * (self._at_points(T) - self.ambient))

    def magnitude(self, T):
        return self._vector(self._coefficient(T) * (np.abs(self._at_points(T)) + np.abs(self.ambient)))

    def tangent(self, T):
        return self._matrix((1 + self.exponent) * self._coefficient(T))

    def linearized(self):
        h = self.emissivity * self.start_difference ** self.exponent
        return self._matrix(h), self._vector(h * self.ambient)

    def newton(self, *args):
        return _newton(self, *args)


class NonlinearEdges:
    """The sum of nonlinear edge terms (radiation, natural convection) for one Newton solve."""

    def __init__(self, *parts):
        self.parts = [p for p in parts if p is not None]
        self.n = self.parts[0].n
        self.edges = np.concatenate([p.edges for p in self.parts])
        self.emissivity = np.concatenate([p.emissivity for p in self.parts])
        self.ambient = np.concatenate([p.ambient for p in self.parts])
        self.nodes = np.unique(np.concatenate([p.nodes for p in self.parts]))
        self.active = any(p.active for p in self.parts)

    def outward(self, T):
        return sum(p.outward(T) for p in self.parts)

    def magnitude(self, T):
        return sum(p.magnitude(T) for p in self.parts)

    def tangent(self, T):
        return sum(p.tangent(T) for p in self.parts)

    def linearized(self):
        pairs = [p.linearized() for p in self.parts]
        return sum(m for m, _ in pairs), sum(v for _, v in pairs)

    def newton(self, *args):
        return _newton(self, *args)


def _triple(condition, tag):
    if (isinstance(condition, (str, bytes, Mapping)) or not isinstance(condition, (tuple, list))
            or len(condition) not in (2, 3)):
        raise ValueError(f"natural_convection[{tag!r}] must be an (h0, ambient_temperature) or "
                         "(h0, ambient_temperature, exponent) tuple")
    return condition


def natural_convection_2d(mesh, p, t, prescribed, natural_convection, measure):
    """The validated ``NaturalConvection2D`` of the ``natural_convection`` mapping, or None.

    Edges are validated as the convection edges are (exterior, one owner, no duplicates within
    the mapping, not between two prescribed nodes) before any callback runs. h0 >= 0 and the
    ambient are scalars or callbacks; 0 <= n <= 1 is a constant. In axisymmetric coordinates the
    weights carry 2*pi*r and a nonzero h0 on a symmetry-axis edge is refused. The linear start
    uses max(1 K, the largest |T_D - T_ambient|) over the prescribed temperatures, or 1 K.
    """
    if natural_convection is None:
        return None
    if not isinstance(natural_convection, Mapping):
        raise ValueError("natural_convection must map boundary edge tags to (h0, ambient_temperature) or "
                         "(h0, ambient_temperature, exponent) tuples")
    for tag, condition in natural_convection.items():
        _triple(condition, tag)
    geometry = scalar_boundary_geometry(mesh, p, t, prescribed, None, natural_convection,
                                        convection_name="natural_convection")
    edges_all, weights_all, h0_all, ambient_all, n_all = [], [], [], [], []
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
        condition = _triple(natural_convection[tag], tag)
        h0 = evaluate(condition[0], f"natural_convection[{tag!r}] h0")
        ambient = evaluate(condition[1], f"natural_convection[{tag!r}] ambient_temperature")
        exponent = (finite_scalar(condition[2], f"natural_convection[{tag!r}] exponent") if len(condition) == 3
                    else DEFAULT_EXPONENT)
        if np.any(h0 < 0):
            raise ValueError(f"natural_convection[{tag!r}] h0 must be >= 0")
        if not 0 <= exponent <= 1:
            raise ValueError(f"natural_convection[{tag!r}] exponent must lie in [0, 1]")
        if measure.axisymmetric:
            radius = measure.nodes[edges, 0]
            on_axis = np.all(radius == 0, axis=1)
            if np.any(h0[on_axis] != 0):
                raise ValueError("a nonzero natural_convection h0 on the symmetry axis is not permitted "
                                 f"(natural_convection tag {tag!r})")
            weights = weights*2*np.pi*np.einsum("qa,ea->eq", shape, radius)
        edges_all.append(edges)
        weights_all.append(weights)
        h0_all.append(h0)
        ambient_all.append(ambient)
        n_all.append(np.full((len(edges), 1), exponent))
    if not edges_all:
        return None
    ambient = np.concatenate(ambient_all)
    start = START_DIFFERENCE
    if prescribed:
        values = np.array([float(np.asarray(v)) for v in prescribed.values()])
        start = max(start, float(np.max(np.abs(values[:, None] - np.unique(ambient)[None, :]))))
    return NaturalConvection2D(len(p), np.concatenate(edges_all).astype(int), shape, np.concatenate(weights_all),
                               np.concatenate(h0_all), ambient, np.concatenate(n_all), start)
