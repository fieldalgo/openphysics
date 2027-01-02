# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small-strain bulk mechanics for straight-sided Tet10 elements: isotropic, or with a (T, 6, 6) stiffness."""

from collections.abc import Mapping

import numpy as np
from scipy import sparse

from . import _anisotropic3d
from ._elasticity3d import NodalLoad, body_force_rows, callable_traction_load, elastic_moduli, element_geometry, load_vector
from .quadratic_mesh3d import QuadraticMesh3D, TET10_EDGES


def tet10_basis(barycentric):
    """P2 shape values and derivatives with respect to the four barycentric coordinates."""
    start, end = TET10_EDGES.T
    values = np.column_stack((barycentric * (2 * barycentric - 1),
                              4 * barycentric[:, start] * barycentric[:, end]))
    deriv = np.zeros((len(barycentric), 10, 4))
    vertices = np.arange(4)
    deriv[:, vertices, vertices] = 4 * barycentric - 1
    edges = np.arange(4, 10)
    deriv[:, edges, start] = 4 * barycentric[:, end]
    deriv[:, edges, end] = 4 * barycentric[:, start]
    return values, deriv


# Positive four-point degree-two rule for the stiffness. The symmetric
# degree-three rule integrates quadratic eigenstrain times a linear test gradient.
STIFFNESS_POINTS = (1 - 1 / np.sqrt(5)) / 4 + np.eye(4) / np.sqrt(5)
_, _D2 = tet10_basis(STIFFNESS_POINTS)
_GAUSS3 = np.vstack((np.full(4, 1 / 4), (1 + 2 * np.eye(4)) / 6))
_N3, _D3 = tet10_basis(_GAUSS3)
_W3 = np.array([-4 / 5, 9 / 20, 9 / 20, 9 / 20, 9 / 20])
_THERMAL_WORK = np.einsum("q,qb,qak->bak", _W3, _N3, _D3)
_BODY_WEIGHTS = np.repeat([-1 / 20, 1 / 5], [4, 6])
_CHUNK = 256


def chunks(size):
    for first in range(0, size, _CHUNK):
        yield slice(first, first + _CHUNK)


def bulk_stiffness(mesh, gradients, volumes, shear, lame, tensor=None):
    """The stiffness of straight-sided elements, from their constant barycentric gradients and volumes."""
    identity = np.eye(3)

    def blocks_of(s):
        grad = _D2 @ gradients[s, None]
        if tensor is not None:
            blocks = _anisotropic3d.element_blocks(tensor[s, None], grad).sum(axis=1)
        else:
            direct = np.einsum("tqai,tqbj->tabij", grad, grad)
            dot = np.trace(direct, axis1=-2, axis2=-1)
            blocks = (lame[s, None, None, None, None] * direct
                      + shear[s, None, None, None, None]
                      * (direct.swapaxes(-1, -2) + dot[:, :, :, None, None] * identity))
        blocks *= volumes[s, None, None, None, None] / 4
        return blocks

    return assemble_blocks(mesh, blocks_of)


def assemble_blocks(mesh, blocks_of):
    """Assemble the element matrices ``blocks_of(slice)`` (t, 10, 10, 3, 3) into nodal 3x3 blocks, bounding
    temporary storage by chunk size."""
    tets = mesh.tets
    incidence = sparse.csr_matrix((np.ones(tets.size, dtype=bool),
                                   (np.repeat(np.arange(len(tets)), 10), tets.ravel())),
                                  shape=(len(tets), mesh.num_nodes))
    pattern = (incidence.T @ incidence).tocsr()
    pattern.sort_indices()
    rows = np.repeat(np.arange(mesh.num_nodes, dtype=np.int64), np.diff(pattern.indptr))
    keys = mesh.num_nodes * rows + pattern.indices
    data = np.zeros((len(keys), 3, 3))
    for s in chunks(len(tets)):
        blocks = blocks_of(s)
        indices = tets[s, :, None] * np.int64(mesh.num_nodes) + tets[s, None, :]
        np.add.at(data, np.searchsorted(keys, indices), blocks)
    matrix = sparse.bsr_matrix((data, pattern.indices, pattern.indptr),
                               shape=(3 * mesh.num_nodes, 3 * mesh.num_nodes)).tocsr()
    matrix.eliminate_zeros()
    if not np.isfinite(matrix.data).all():
        raise ValueError("quadratic stiffness exceeds floating-point range")
    return matrix


def applied_load(mesh, volumes, body_force_density, traction, *, complex_amplitude=False):
    """(N, 3) consistent nodal forces; ``complex_amplitude`` takes constant phasors."""
    applied = np.zeros(mesh.nodes.shape, dtype=complex if complex_amplitude else float)
    if body_force_density is not None:
        body = body_force_rows(body_force_density, len(mesh.tets), complex_amplitude=complex_amplitude)
        weights = volumes[:, None] * _BODY_WEIGHTS
        np.add.at(applied, mesh.tets, weights[:, :, None] * body)
    if traction is not None:
        if not isinstance(traction, Mapping):
            raise ValueError("traction must map exterior face tags to Cartesian vectors")
        for tag, value in traction.items():
            if tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
                raise ValueError(f"traction requires a nonempty exterior face tag, got {tag!r}")
            faces = mesh.tagged_faces[tag]
            if isinstance(value, NodalLoad):
                applied += value.on(mesh, faces)
                continue
            if callable(value):
                if complex_amplitude:
                    raise ValueError("traction callbacks are not taken by harmonic solves; give constant amplitudes")
                applied += callable_traction_load(mesh.nodes, mesh.tets[:, :4], faces, value, quadratic=True)
                continue
            load = load_vector(value, "traction", complex_amplitude)
            points = mesh.nodes[faces[:, :3]]
            area = np.linalg.norm(np.cross(points[:, 1] - points[:, 0],
                                           points[:, 2] - points[:, 0]), axis=1) / 2
            # The three corner shape functions each integrate to zero on a
            # triangle, and each midpoint shape function integrates to area/3.
            np.add.at(applied, faces[:, 3:], area[:, None, None] * load / 3)
    if not np.isfinite(applied).all():
        raise ValueError("quadratic mechanical load exceeds floating-point range")
    return applied


class QuadraticBulk:
    """Element stiffness, consistent loads, and stress integrals for one P2 mesh."""

    tensor = None

    def __init__(self, mesh, *, youngs_modulus=None, poisson_ratio=None, elasticity_tensor=None,
                 body_force_density=None, traction=None):
        if not isinstance(mesh, QuadraticMesh3D):
            raise TypeError("quadratic elasticity takes a QuadraticMesh3D")
        self.mesh = mesh
        self.gradients, self.volumes = element_geometry(mesh.linear_mesh)
        _anisotropic3d.require_one_material(youngs_modulus, poisson_ratio, elasticity_tensor)
        if elasticity_tensor is None:
            young, poisson, self.shear, self.lame = elastic_moduli(
                mesh.linear_mesh, youngs_modulus, poisson_ratio)
            self.pressure_per_strain = young / (1 - 2 * poisson)
        else:
            self.tensor = _anisotropic3d.tensor_table(mesh.linear_mesh, elasticity_tensor)
            self.shear = self.lame = None
        self.stiffness = bulk_stiffness(mesh, self.gradients, self.volumes, self.shear, self.lame, self.tensor)
        self.applied = applied_load(mesh, self.volumes, body_force_density, traction)

    def thermal_strain(self, delta, alpha):
        """Expansion strain at the ten local nodes of every element: (T, 10) isotropic, (T, 10, 6) for alpha (T, 6)."""
        mesh = self.mesh
        if delta.shape == (mesh.linear_mesh.num_nodes,):
            corner = delta[mesh.tets[:, :4]]
            start, end = TET10_EDGES.T
            local = np.column_stack((corner, corner[:, start] / 2 + corner[:, end] / 2))
        elif delta.shape == (mesh.num_nodes,):
            local = delta[mesh.tets]
        else:
            raise ValueError("temperature requires one value per vertex or per quadratic node")
        strain = alpha[:, None] * local if self.tensor is None else local[:, :, None] * alpha[:, None]
        if not np.isfinite(strain).all():
            raise ValueError("thermal expansion strain exceeds floating-point range")
        return strain

    def thermal_load(self, thermal_strain):
        """Consistent thermal load in N from the exact cubic virtual-work integral."""
        force = np.zeros_like(self.mesh.nodes)
        for s in chunks(self.mesh.num_tets):
            if self.tensor is not None:
                stress = _anisotropic3d.stress_tensor(self.tensor[s, None], thermal_strain[s])
                derivative = np.einsum("bak,tkj->tbaj", _THERMAL_WORK, self.gradients[s], optimize=True)
                np.add.at(force, self.mesh.tets[s], np.einsum("t,tbij,tbaj->tai", self.volumes[s], stress, derivative,
                                                               optimize=True))
                continue
            local_deriv = (thermal_strain[s] @ _THERMAL_WORK.reshape(10, 40)).reshape(-1, 10, 4)
            local_force = local_deriv @ self.gradients[s]
            local_force *= (self.pressure_per_strain[s] * self.volumes[s])[:, None, None]
            np.add.at(force, self.mesh.tets[s], local_force)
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
        identity = np.eye(3)
        for s in chunks(mesh.num_tets):
            nodes = mesh.tets[s]
            grad = _D3 @ self.gradients[s, None]
            u = displacement[nodes]
            # Removing each element's rigid translation before differentiation
            # also preserves tiny stresses used for interface force recovery.
            grad_u = np.einsum("tai,tqaj->tqij", u - u[:, :1], grad)
            strain_q = (grad_u + grad_u.swapaxes(-1, -2)) / 2
            strain[s] = np.einsum("q,tqij->tij", _W3, strain_q)
            elastic = strain_q
            if self.tensor is not None:
                elastic = _anisotropic3d.components(strain_q)
                if thermal_strain is not None:
                    theta = thermal_strain[s]
                    elastic = elastic - theta[:, :1] - _N3 @ (theta - theta[:, :1])
                stress_q = _anisotropic3d.stress_tensor(self.tensor[s, None], elastic)
            else:
                if thermal_strain is not None:
                    theta = thermal_strain[s]
                    thermal_q = theta[:, :1] + (theta - theta[:, :1]) @ _N3.T
                    elastic = strain_q - thermal_q[:, :, None, None] * identity
                stress_q = (2 * self.shear[s, None, None, None] * elastic
                            + self.lame[s, None, None, None]
                            * np.trace(elastic, axis1=-2, axis2=-1)[:, :, None, None] * identity)
            stress[s] = np.einsum("q,tqij->tij", _W3, stress_q)
            forces = np.einsum("q,tqij,tqaj->tai", _W3, stress_q, grad)
            forces *= self.volumes[s, None, None]
            np.add.at(internal, nodes, forces)
            if force_scale:
                np.add.at(absolute, nodes, np.abs(forces))
        if not all(np.isfinite(arr).all() for arr in (strain, stress, internal)):
            raise ValueError("quadratic elastic fields exceed floating-point range")
        if force_scale:
            return strain, stress, internal, absolute
        return strain, stress, internal
