# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Surface radiation to the surroundings on tetrahedral heat meshes (package-private).

The 3D counterpart of ``galerkin._radiation``: exterior triangles of a tagged face lose
q = emissivity * sigma * (T**4 - T_ambient**4) (absolute K, no view factors). ``radiation`` maps
``mesh.tagged_faces`` tags to constant (emissivity, ambient_temperature) pairs, as 3D convection
takes constants. The radiated rate and its exact tangent are integrated with Radon's seven-point
triangle rule, exact for the degree-5 integrands of a linear face temperature.
``solve_steady_radiating`` is the Newton solve of ``galerkin.thermal3d.solve_steady_heat_3d``
when an emissivity is positive; internal, consistent SI units.
"""
from collections.abc import Mapping

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from ._radiation import SIGMA, newton
from ._tetra_materials import refuse_live_3d
from ._thermal3d import boundary_system, fully_prescribed_tag
from .core.checks import finite_scalar
from .core.tets import tet_gradients

__all__ = ["SurfaceRadiation3D", "surface_radiation_3d", "solve_steady_radiating"]

_R15 = np.sqrt(15.0)
_A1, _B1 = (6 - _R15) / 21, (9 + 2 * _R15) / 21
_A2, _B2 = (6 + _R15) / 21, (9 - 2 * _R15) / 21
#: Radon's 7-point rule (degree 5): barycentric points (7, 3) and weights summing to 1.
RULE_POINTS = np.array([[1 / 3, 1 / 3, 1 / 3],
                        [_A1, _A1, _B1], [_A1, _B1, _A1], [_B1, _A1, _A1],
                        [_A2, _A2, _B2], [_A2, _B2, _A2], [_B2, _A2, _A2]])
RULE_WEIGHTS = np.array([9 / 40, *[(155 - _R15) / 1200] * 3, *[(155 + _R15) / 1200] * 3])


class SurfaceRadiation3D:
    """Radiating triangles: (F,3) nodes, (F,) areas, emissivity and ambient temperature per face.

    The interface of ``galerkin._radiation.SurfaceRadiation`` (outward, magnitude, tangent,
    linearized, nodes, active, emissivity), so that ``galerkin._radiation.newton`` drives it.
    """

    def __init__(self, n, faces, area, emissivity, ambient):
        self.n, self.faces = n, np.asarray(faces, dtype=int)
        self.weights = area[:, None] * RULE_WEIGHTS[None, :]          # (F, 7)
        self.emissivity = np.repeat(emissivity[:, None], len(RULE_WEIGHTS), axis=1)
        self.ambient = np.repeat(ambient[:, None], len(RULE_WEIGHTS), axis=1)
        self.nodes = np.unique(self.faces)
        self.active = bool(np.any(emissivity > 0))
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

    def outward(self, T):
        return self._vector(self.emissivity * SIGMA * (self._at_points(T) ** 4 - self.ambient ** 4))

    def magnitude(self, T):
        return self._vector(self.emissivity * SIGMA * (self._at_points(T) ** 4 + self.ambient ** 4))

    def tangent(self, T):
        return self._matrix(4 * self.emissivity * SIGMA * self._at_points(T) ** 3)

    def linearized(self):
        h = 4 * self.emissivity * SIGMA * self.ambient ** 3
        return self._matrix(h), self._vector(h * self.ambient)


def surface_radiation_3d(mesh, exterior_faces, prescribed, radiation):
    """The validated ``SurfaceRadiation3D`` of ``radiation``, or None.

    Faces are validated as the convection faces are (nonempty exterior tag, no duplicate
    triangle within ``radiation``, not every triangle fully prescribed); values are finite
    real NumPy scalars with 0 <= emissivity <= 1 and ambient_temperature > 0 K.
    """
    if radiation is None:
        return None
    if not isinstance(radiation, Mapping):
        raise ValueError("radiation must map exterior face tags to (emissivity, ambient_temperature) pairs")
    exterior = {tuple(face) for face in np.sort(exterior_faces, axis=1)}
    used = set()
    faces_all, area_all, eps_all, ambient_all = [], [], [], []
    for tag, value in radiation.items():
        label = f"radiation on {tag!r}"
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
        if isinstance(value, (str, bytes, Mapping)) or not isinstance(value, (tuple, list)) or len(value) != 2:
            raise ValueError(f"{label} must be an (emissivity, ambient_temperature) pair")
        emissivity = finite_scalar(value[0], f"{label} emissivity")
        ambient = finite_scalar(value[1], f"{label} ambient temperature")
        if not 0 <= emissivity <= 1:
            raise ValueError(f"{label} emissivity must lie in [0, 1]")
        if ambient <= 0:
            raise ValueError(f"{label} ambient temperature must be an absolute temperature > 0 K")
        points = mesh.nodes[faces]
        area = 0.5 * np.linalg.norm(np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]), axis=1)
        if not np.all(np.isfinite(area) & (area > 0)):
            raise ValueError(f"{label} requires finite, positive face areas")
        faces_all.append(faces)
        area_all.append(area)
        eps_all.append(np.full(len(faces), emissivity))
        ambient_all.append(np.full(len(faces), ambient))
    if not faces_all:
        return None
    return SurfaceRadiation3D(mesh.num_nodes, np.concatenate(faces_all), np.concatenate(area_all),
                              np.concatenate(eps_all), np.concatenate(ambient_all))


def solve_steady_radiating(mesh, radiating, *, stiffness, k, load, prescribed, samples, labels, offsets,
                           anchored, balance_tolerance, residual_tolerance):
    """The steady radiating solve on one reference temperature per connected component.

    Returns (temperature, heat_flux, reaction, residual, outward, convective, radiative,
    balance_error, fixed, newton_residuals). A component without prescribed temperature or
    positive convection is anchored at the ambient of its first radiating face. Direct sparse
    solves; Newton from the solution linearized at the ambient temperature.
    """
    n = mesh.num_nodes
    offsets, anchored = offsets.copy(), anchored.copy()
    for face, eps, ambient in zip(radiating.faces, radiating.emissivity[:, 0], radiating.ambient[:, 0]):
        component = labels[face[0]]
        if eps > 0 and not anchored[component]:
            offsets[component], anchored[component] = ambient, True
    if not anchored.all():
        raise ValueError("each connected component of the mesh needs a Dirichlet node, positive convection or "
                         f"positive radiation; components {np.flatnonzero(~anchored).tolist()} have none")
    robin, outward, ambient = boundary_system(samples, labels, offsets)
    node_offsets = offsets[labels]
    system = (stiffness + robin).tocsr()
    rhs = load - outward + ambient
    if not (np.all(np.isfinite(system.data)) and np.all(np.isfinite(rhs))):
        raise ValueError("assembled heat system exceeds floating-point range")
    fixed = np.array(sorted(prescribed), dtype=int)
    free = np.setdiff1d(np.arange(n), fixed)
    start = np.zeros(n)
    start[fixed] = [prescribed[node] - node_offsets[node] for node in fixed]

    def solve_free(matrix, right):
        out = np.zeros(n)
        if len(free):
            out[free] = splu(matrix[free][:, free].tocsc()).solve(right[free])
        return out

    linear_matrix, linear_load = radiating.linearized()
    first_rhs = rhs + linear_load - linear_matrix @ node_offsets - (system + linear_matrix) @ start
    try:
        increment = start + solve_free((system + linear_matrix).tocsr(), first_rhs)
    except (RuntimeError, ValueError) as exc:
        raise ValueError("singular or ill-conditioned constrained heat system") from exc

    def residual_of(u):
        return system @ u - rhs + radiating.outward(u + node_offsets)

    def scale_of(u):
        return max(float(np.max(abs(system) @ np.abs(u) + np.abs(rhs) + radiating.magnitude(u + node_offsets))),
                   np.finfo(float).tiny)

    def solve_increment(tangent, residual):
        return solve_free((system + tangent).tocsr(), -residual)

    # natural convection (galerkin._natural_convection3d) brings its own call of the shared Newton loop
    step = getattr(radiating, "newton", None)
    if step is not None:
        increment, history = step(node_offsets, increment, fixed, free, residual_of, solve_increment, scale_of)
    else:
        increment, history = newton(radiating, node_offsets, increment, fixed, free, residual_of, solve_increment,
                                    scale_of)
    temperature = increment + node_offsets
    temperature[fixed] = [prescribed[node] for node in fixed]
    radiative = radiating.outward(temperature)
    residual = system @ increment - rhs + radiative
    if not (np.all(np.isfinite(temperature)) and np.all(np.isfinite(residual))):
        raise ValueError("nonfinite heat solution or residual")
    scale = scale_of(increment)
    if len(free) and np.linalg.norm(residual[free], np.inf) > residual_tolerance * scale:
        raise ValueError("heat solve failed the normalized free residual tolerance")
    reaction = np.zeros(n)
    reaction[fixed] = residual[fixed]
    convective = robin @ increment - ambient
    rates = (load, reaction, -outward, -convective, -radiative)
    balance_scale = max(sum(float(np.abs(rate).sum()) for rate in rates)
                        + float(radiating.magnitude(temperature).sum()), np.finfo(float).tiny)
    balance_error = abs(sum(float(rate.sum()) for rate in rates)) / balance_scale
    if not np.isfinite(balance_error) or balance_error > balance_tolerance:
        raise ValueError("heat solve failed the normalized heat balance tolerance")
    gradients, _ = tet_gradients(mesh)
    local = increment[mesh.tets] + (node_offsets[mesh.tets] - node_offsets[mesh.tets[:, :1]])
    flux = -k[:, None] * np.einsum("tnd,tn->td", gradients, local)
    return temperature, flux, reaction, residual, outward, convective, radiative, balance_error, fixed, tuple(history)
