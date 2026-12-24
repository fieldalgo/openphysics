# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Isotropic small-strain bulk mechanics for curved (isoparametric) Tet10 elements, ``CurvedMesh3D``.

One rule serves the stiffness, the thermal load, the stresses and the forces they give, so that the solution is in
balance with its own stresses. In a curved element det J times the gradient of a shape function is a cubic. The rule
here is exact for cubics, which the straight elements' four points are not: a uniform stress is reproduced to rounding
on any mesh, with the forces of every free node in balance.
"""
from collections.abc import Mapping

import numpy as np

from ._curved_shapes import FACE_DEGREE, face_points, face_shapes, gradients, shape_derivatives
from ._elasticity3d import body_force_rows, elastic_moduli, load_vector, outward_normals
from ._quadratic_bulk3d import QuadraticBulk, assemble_blocks, chunks, tet10_basis
from .core.quadrature import triangle_symmetric_rule
from .curved_mesh3d import CurvedMesh3D

# eight positive points, exact to degree 3: two orbits of (a, a, a, 1 - 3 a)
_ORBITS = ((0.3280546967114266, 0.1385279665118621), (0.1069522739329308, 0.1114720334881379))
BARY = np.vstack([np.full((4, 4), a) + (1 - 4 * a) * np.eye(4) for a, _ in _ORBITS])
WEIGHTS = np.repeat([w for _, w in _ORBITS], 4)


def face_load(mesh, faces, value):
    """(F, 6, 3) consistent loads in N of a traction on six-node faces: a constant vector (Pa), or
    ``value(points (Q, 3), outward unit normals (Q, 3)) -> (Q, 3)``."""
    bary, weights = triangle_symmetric_rule(FACE_DEGREE)
    shape, _ = face_shapes(bary)
    points, area = face_points(mesh, faces, bary)
    size = np.linalg.norm(area, axis=2)
    if not callable(value):
        return np.einsum("q,fq,qn,i->fni", weights, size, shape, value)
    corners = mesh.nodes[faces[:, :3]]
    flat = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    outward = outward_normals(mesh.nodes, mesh.tets[:, :4], faces[:, :3])
    sign = np.where(np.einsum("fi,fi->f", flat, outward) < 0, -1.0, 1.0)
    normals = area / size[..., None] * sign[:, None, None]
    values = np.asarray(value(points.reshape(-1, 3).copy(), normals.reshape(-1, 3).copy()))
    count = size.size
    if values.dtype.kind not in "iuf" or values.shape != (count, 3) or not np.all(np.isfinite(values)):
        raise ValueError(f"a traction callback must return finite real values of shape ({count}, 3) in Pa")
    return np.einsum("q,fq,qn,fqi->fni", weights, size, shape, values.astype(float).reshape(points.shape))


class CurvedBulk(QuadraticBulk):
    """``QuadraticBulk``'s stiffness, consistent loads and stress integrals on a ``CurvedMesh3D``."""

    bary, weights = BARY, WEIGHTS

    def __init__(self, mesh, *, youngs_modulus, poisson_ratio, body_force_density=None, traction=None):
        if not isinstance(mesh, CurvedMesh3D):
            raise TypeError("curved elasticity takes a CurvedMesh3D")
        self.mesh = mesh
        self.values, _ = tet10_basis(self.bary)
        self.derivatives = shape_derivatives(self.bary)
        young, poisson, self.shear, self.lame = elastic_moduli(mesh.linear_mesh, youngs_modulus, poisson_ratio)
        self.pressure_per_strain = young / (1 - 2 * poisson)
        self.stiffness = assemble_blocks(mesh, self._blocks)
        self.applied = self._applied(body_force_density, traction)

    def _points(self, s):
        """Gradients (t, Q, 10, 3) and volume weights (t, Q) in m^3 of a batch."""
        grad, det = gradients(self.mesh, s, self.derivatives)
        return grad, det * self.weights / 6

    def _blocks(self, s):
        grad, volume = self._points(s)
        direct = np.einsum("tq,tqai,tqbj->tabij", volume, grad, grad, optimize=True)
        dot = np.trace(direct, axis1=-2, axis2=-1)
        return (self.lame[s, None, None, None, None] * direct + self.shear[s, None, None, None, None]
                * (direct.swapaxes(-1, -2) + dot[:, :, :, None, None] * np.eye(3)))

    def _applied(self, body_force_density, traction):
        mesh = self.mesh
        applied = np.zeros_like(mesh.nodes)
        if body_force_density is not None:
            np.add.at(applied, mesh.tets,
                      mesh.shape_volumes()[:, :, None] * body_force_rows(body_force_density, len(mesh.tets)))
        if traction is not None:
            if not isinstance(traction, Mapping):
                raise ValueError("traction must map exterior face tags to Cartesian vectors")
            for tag, value in traction.items():
                if tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
                    raise ValueError(f"traction requires a nonempty exterior face tag, got {tag!r}")
                faces = mesh.tagged_faces[tag]
                load = value if callable(value) else load_vector(value, "traction")
                np.add.at(applied, faces, face_load(mesh, faces, load))
        if not np.isfinite(applied).all():
            raise ValueError("quadratic mechanical load exceeds floating-point range")
        return applied

    def thermal_load(self, thermal_strain):
        """Thermal load in N with the rule of the stresses."""
        force = np.zeros_like(self.mesh.nodes)
        for s in chunks(self.mesh.num_tets):
            grad, volume = self._points(s)
            pressure = self.pressure_per_strain[s, None] * (thermal_strain[s] @ self.values.T) * volume
            np.add.at(force, self.mesh.tets[s], np.einsum("tq,tqai->tai", pressure, grad))
        if not np.isfinite(force).all():
            raise ValueError("quadratic thermal load exceeds floating-point range")
        return force

    def fields(self, displacement, thermal_strain=None, *, force_scale=False):
        """Volume-mean total strain and stress, and stress-integrated nodal forces (N)."""
        mesh = self.mesh
        strain = np.empty((mesh.num_tets, 3, 3))
        stress = np.empty_like(strain)
        internal = np.zeros_like(mesh.nodes)
        absolute = np.zeros_like(internal) if force_scale else None
        for s in chunks(mesh.num_tets):
            grad, volume = self._points(s)
            strain_q, stress_q = self._point_fields(s, grad, displacement, thermal_strain)
            share = volume / volume.sum(axis=1, keepdims=True)
            strain[s] = np.einsum("tq,tqij->tij", share, strain_q)
            stress[s] = np.einsum("tq,tqij->tij", share, stress_q)
            forces = np.einsum("tq,tqij,tqaj->tai", volume, stress_q, grad, optimize=True)
            np.add.at(internal, mesh.tets[s], forces)
            if force_scale:
                np.add.at(absolute, mesh.tets[s], np.abs(forces))
        if not all(np.isfinite(arr).all() for arr in (strain, stress, internal)):
            raise ValueError("quadratic elastic fields exceed floating-point range")
        if force_scale:
            return strain, stress, internal, absolute
        return strain, stress, internal

    def _point_fields(self, s, grad, displacement, thermal_strain):
        u = displacement[self.mesh.tets[s]]
        # without each element's rigid translation, as for straight elements
        grad_u = np.einsum("tai,tqaj->tqij", u - u[:, :1], grad)
        strain = (grad_u + grad_u.swapaxes(-1, -2)) / 2
        elastic = strain
        if thermal_strain is not None:
            theta = thermal_strain[s]
            elastic = strain - (theta[:, :1] + (theta - theta[:, :1]) @ self.values.T)[:, :, None, None] * np.eye(3)
        stress = (2 * self.shear[s, None, None, None] * elastic + self.lame[s, None, None, None]
                  * np.trace(elastic, axis1=-2, axis2=-1)[:, :, None, None] * np.eye(3))
        return strain, stress
