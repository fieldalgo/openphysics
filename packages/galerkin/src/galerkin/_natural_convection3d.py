# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Natural convection with a temperature-dependent coefficient on tetrahedral heat meshes (package-private).

Exterior triangles of a tagged face lose q = h0 |T - T_ambient|^n (T - T_ambient): a convection
coefficient h(T) = h0 |T - T_ambient|^n, by default n = 1/4 (laminar natural convection).
``natural_convection`` maps ``mesh.tagged_faces`` tags to constant (h0, ambient_temperature) or
(h0, ambient_temperature, n) tuples. The rate and its exact tangent (1 + n) h0 |T - T_ambient|^n are
integrated with Radon's seven-point rule, as ``galerkin._radiation3d`` integrates radiation.

The class has the interface of ``galerkin._radiation3d.SurfaceRadiation3D`` (outward, magnitude,
tangent, linearized, nodes, faces, emissivity, ambient, active), so that
``galerkin._radiation3d.solve_steady_radiating`` drives it, alone or summed with radiation
(``NonlinearFaces``), with the shared ``galerkin._heat_newton.newton`` and its ``HeatNewtonError``
(``newton`` below). Its ``emissivity`` holds h0 (a positive value anchors a component, as a positive
emissivity does) and its ``nodes`` are empty: no step is halved for it.
"""
from collections.abc import Mapping

import numpy as np
import scipy.sparse as sp

from ._heat_newton import HeatNewtonError
from ._heat_newton import newton as _newton
from ._radiation3d import RULE_POINTS, RULE_WEIGHTS
from ._tetra_materials import refuse_live_3d
from ._thermal3d import fully_prescribed_tag
from .core.checks import finite_scalar

__all__ = ["DEFAULT_EXPONENT", "NaturalConvection3D", "NonlinearFaces", "natural_convection_3d", "newton"]

#: n of h(T) = h0 |T - T_ambient|^n when a tag gives only (h0, ambient_temperature): laminar natural convection
DEFAULT_EXPONENT = 0.25
#: the smallest temperature difference of the linear start, h_start = h0 * max(1 K, |T_D - T_ambient|)^n
START_DIFFERENCE = 1.0


class NaturalConvection3D:
    """Convecting triangles with h(T) = h0 |T - T_ambient|^n: (F,3) nodes, (F,) areas, h0, ambient, n.

    ``start_difference`` (K) sets the linear start of the Newton solve, h_start = h0 * start^n.
    """

    def __init__(self, n, faces, area, h0, ambient, exponent, start_difference):
        self.n, self.faces = n, np.asarray(faces, dtype=int)
        self.weights = area[:, None] * RULE_WEIGHTS[None, :]          # (F, 7)
        q = len(RULE_WEIGHTS)
        self.emissivity = np.repeat(h0[:, None], q, axis=1)          # h0, named for the anchoring of the solve
        self.ambient = np.repeat(ambient[:, None], q, axis=1)
        self.exponent = np.repeat(exponent[:, None], q, axis=1)
        self.start_difference = float(start_difference)
        self.nodes = np.zeros(0, dtype=int)                           # no positivity constraint
        self.active = bool(np.any(h0 > 0))
        self._rows = np.repeat(self.faces, 3, axis=1).ravel()
        self._cols = np.tile(self.faces, (1, 3)).ravel()

    def _at_points(self, T):
        return np.asarray(T)[self.faces] @ RULE_POINTS.T                 # (F, 7)

    def _vector(self, density):
        local = np.einsum("fq,qa,fq->fa", self.weights, RULE_POINTS, density)
        return np.bincount(self.faces.ravel(), local.ravel(), minlength=self.n)

    def _matrix(self, density):
        local = np.einsum("fq,qa,qb,fq->fab", self.weights, RULE_POINTS, RULE_POINTS, density)
        return sp.coo_matrix((local.ravel(), (self._rows, self._cols)), shape=(self.n, self.n)).tocsr()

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
        return newton(self, *args)


class NonlinearFaces:
    """The sum of nonlinear face terms (radiation, natural convection) for one Newton solve."""

    def __init__(self, *parts):
        self.parts = [p for p in parts if p is not None]
        self.n = self.parts[0].n
        self.faces = np.concatenate([p.faces for p in self.parts])
        self.emissivity = np.concatenate([p.emissivity[:, :1] for p in self.parts])
        self.ambient = np.concatenate([p.ambient[:, :1] for p in self.parts])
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
        return newton(self, *args)


def newton(faces, offsets, increment, fixed, free, residual_of, solve_increment, scale_of):
    """``galerkin._heat_newton.newton`` for ``faces`` (``NaturalConvection3D`` or ``NonlinearFaces``):
    a step is halved only while a radiating node of ``faces.nodes`` would be at a nonpositive
    temperature; ``HeatNewtonError`` when it does not converge."""
    radiating = len(faces.nodes) > 0
    return _newton(offsets, increment, fixed, free, residual_of, solve_increment, scale_of,
                   tangent_of=faces.tangent, admissible=lambda trial: bool(np.all(trial[faces.nodes] > 0)),
                   subject=("radiating and naturally convecting heat solve" if radiating
                            else "naturally convecting heat solve"),
                   inadmissible="Newton step keeps a radiating node at a nonpositive temperature",
                   error=HeatNewtonError)


def natural_convection_3d(mesh, exterior_faces, prescribed, natural_convection):
    """The validated ``NaturalConvection3D`` of ``natural_convection``, or None.

    Faces are validated as convection faces are (nonempty exterior tag, no duplicate triangle within
    ``natural_convection``, not every triangle fully prescribed); values are finite real NumPy scalars
    with h0 >= 0 and 0 <= n <= 1. The linear start uses max(1 K, the largest |T_D - T_ambient|) over the
    prescribed temperatures T_D, or 1 K without one.
    """
    if natural_convection is None:
        return None
    if not isinstance(natural_convection, Mapping):
        raise ValueError("natural_convection must map exterior face tags to (h0, ambient_temperature) or "
                         "(h0, ambient_temperature, exponent) tuples")
    exterior = {tuple(face) for face in np.sort(exterior_faces, axis=1)}
    used = set()
    faces_all, area_all, h0_all, ambient_all, n_all = [], [], [], [], []
    for tag, value in natural_convection.items():
        label = f"natural_convection on {tag!r}"
        if tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
            raise ValueError(f"{label} needs a nonempty exterior face tag")
        faces = np.asarray(mesh.tagged_faces[tag])
        effective = False
        for face in np.sort(faces, axis=1):
            key = tuple(int(i) for i in face)
            if key not in exterior:
                raise ValueError(f"{label} includes a non-exterior face")
            if key in used:
                raise ValueError(f"{label} includes a duplicate face")
            effective = effective or not all(node in prescribed for node in key)
            used.add(key)
        if not effective:
            raise ValueError(fully_prescribed_tag(label))
        refuse_live_3d(value, label)
        if (isinstance(value, (str, bytes, Mapping)) or not isinstance(value, (tuple, list))
                or len(value) not in (2, 3)):
            raise ValueError(f"{label} must be an (h0, ambient_temperature) or (h0, ambient_temperature, "
                             "exponent) tuple")
        h0 = finite_scalar(value[0], f"{label} coefficient h0")
        ambient = finite_scalar(value[1], f"{label} ambient temperature")
        exponent = finite_scalar(value[2], f"{label} exponent") if len(value) == 3 else DEFAULT_EXPONENT
        if h0 < 0:
            raise ValueError(f"{label} coefficient h0 must be >= 0")
        if not 0 <= exponent <= 1:
            raise ValueError(f"{label} exponent must lie in [0, 1]")
        points = mesh.nodes[faces]
        area = 0.5 * np.linalg.norm(np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]), axis=1)
        if not np.all(np.isfinite(area) & (area > 0)):
            raise ValueError(f"{label} requires finite, positive face areas")
        faces_all.append(faces)
        area_all.append(area)
        h0_all.append(np.full(len(faces), h0))
        ambient_all.append(np.full(len(faces), ambient))
        n_all.append(np.full(len(faces), exponent))
    if not faces_all:
        return None
    ambient = np.concatenate(ambient_all)
    start = START_DIFFERENCE
    if prescribed:
        values = np.fromiter(prescribed.values(), dtype=float)
        start = max(start, float(np.max(np.abs(values[:, None] - np.unique(ambient)[None, :]))))
    return NaturalConvection3D(mesh.num_nodes, np.concatenate(faces_all), np.concatenate(area_all),
                               np.concatenate(h0_all), ambient, np.concatenate(n_all), start)
