# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Linear traction-separation on matching, separately numbered tetrahedral faces."""
from collections.abc import Mapping, Sequence

import numpy as np
from scipy import sparse

from ._matched_faces3d import matched_surface_pairs
from ._public import refuse_text
from .core.checks import finite_scalar


def _stiffness_values(normal, tangent):
    if normal is None and tangent is None:
        return {}
    refuse_text("interface_normal_stiffness", normal)
    refuse_text("interface_tangential_stiffness", tangent)
    if not isinstance(normal, Mapping) or not isinstance(tangent, Mapping) or normal.keys() != tangent.keys():
        raise ValueError("interface_normal_stiffness and interface_tangential_stiffness must map the same "
                         "ordered tag pairs to positive stiffnesses in Pa/m")
    values = {}
    for pair in normal:
        coefficients = []
        for name, value in (("interface_normal_stiffness", normal[pair]),
                            ("interface_tangential_stiffness", tangent[pair])):
            k = finite_scalar(value, name)
            if k <= 0:
                raise ValueError(f"{name} must be strictly positive in Pa/m")
            coefficients.append(k)
        values[pair] = coefficients
    return values


def _graph(mesh, pairs):
    if not pairs:
        return None
    edges = np.concatenate([np.column_stack((a.ravel(), b.ravel())) for a, b in pairs])
    return sparse.csr_matrix((np.ones(len(edges), dtype=bool), edges.T), shape=(mesh.num_nodes,) * 2)


def interface_geometry(mesh, perfect, normal, tangent, traction, *, lift_faces=None):
    if perfect is None:
        perfect = ()
    if isinstance(perfect, (str, bytes)) or not isinstance(perfect, Sequence):
        raise ValueError("bonded_interfaces must be a sequence of pairs of exterior face tags")
    values = _stiffness_values(normal, tangent)
    pairs = [*perfect, *values]
    if not pairs:
        return None, None, pairs, []
    geometry = mesh if lift_faces is None else mesh.linear_mesh
    excluded = (geometry.tagged_faces[tag] for tag in (traction or {}))
    exact = []
    elastic = []
    matched = matched_surface_pairs(geometry, pairs, excluded, "mechanical interfaces")
    for i, (pair, a, b) in enumerate(matched):
        if lift_faces is not None:
            a, b = lift_faces(a), lift_faces(b)
        if i < len(perfect):
            exact.append((a, b))
        else:
            elastic.append((a, b, *values[pair]))
    return _graph(mesh, exact), _graph(mesh, [entry[:2] for entry in elastic]), pairs, elastic


def _check_directional_resolution(facet, unit, normal, tangent):
    """Check that Cartesian assembly still resolves the softer material directions."""
    sensitive = np.minimum(normal, tangent) < 1e-6 * np.maximum(normal, tangent)
    if not np.any(sensitive):
        return
    n = unit[sensitive]
    # Pick an axis well away from n so both tangent directions are well defined.
    t = np.cross(n, np.eye(3)[np.argmin(np.abs(n), axis=1)])
    t /= np.hypot.reduce(t, axis=1)[:, None]
    tensor = facet[sensitive]
    for direction, modulus in ((n, normal[sensitive]), (t, tangent[sensitive]),
                               (np.cross(n, t), tangent[sensitive])):
        measured = np.einsum("tij,tj->ti", tensor, direction)
        error = np.max(np.abs(measured - modulus[:, None] * direction), axis=1)
        if np.any(error > 1e-8 * modulus):
            raise ValueError("normal and tangential interface stiffness contrast is unresolved for this face orientation")


class ElasticInterface:
    """Independent trace jumps, with local scaling for stiff reversible interfaces.

    D maps body displacements to their paired differences. H maps scaled jumps
    to nodal interface forces using the consistent triangle mass matrix and the
    original face normal. The coupled equations are K u + D.T H z = f and
    D u = S z. Eliminating z gives the consistent four signed spring blocks.
    Keeping z independent avoids subtracting nearly equal solved displacements
    to recover forces on a stiff interface.
    """

    def __init__(self, mesh, matched, bulk, dofs, free, prescribed, translation, world_prescribed):
        a = np.concatenate([entry[0] for entry in matched])
        b = np.concatenate([entry[1] for entry in matched])
        kn = np.concatenate([np.full(len(faces), normal) for faces, _, normal, _ in matched])
        kt = np.concatenate([np.full(len(faces), tangent) for faces, _, _, tangent in matched])
        # Adjacent named patches can reuse a node pair, even if one pair of
        # tags was named in the opposite order. Give it a single jump vector.
        edges = np.stack((np.minimum(a, b), np.maximum(a, b)), axis=-1)
        nodes, inverse = np.unique(edges.reshape(-1, 2), axis=0, return_inverse=True)
        local = inverse.reshape(a.shape)
        sign = np.where(a < b, 1., -1.)
        count = 3 * len(nodes)
        endpoints = (3 * nodes[:, :, None] + np.arange(3)).transpose(0, 2, 1).reshape(-1, 2)
        row = np.repeat(np.arange(count), 2)
        data = np.tile([1., -1.], count)
        self.difference = sparse.csr_matrix((data, (row, endpoints.ravel())), shape=(count, bulk.shape[0]))
        condensed = sparse.csr_matrix((data, (row, dofs[endpoints.ravel()])), shape=(count, len(prescribed)))
        condensed.eliminate_zeros()

        vertices = mesh.nodes[a]
        vectors = np.cross(vertices[:, 1] - vertices[:, 0], vertices[:, 2] - vertices[:, 0])
        twice_area = np.hypot.reduce(vectors, axis=1)
        unit = vectors / twice_area[:, None]
        # The exact face mass integrates N_i N_j. Quadratic local order
        # is the three vertices followed by the 01, 12 and 20 edge nodes.
        nodes_per_face = a.shape[1]
        if nodes_per_face == 3:
            mass = 1. + np.eye(3)
            area_scale = twice_area / 24
        else:
            mass = np.array([[6, -1, -1, 0, -4, 0], [-1, 6, -1, 0, 0, -4], [-1, -1, 6, -4, 0, 0],
                             [0, 0, -4, 32, 16, 16], [-4, 0, 0, 16, 32, 16], [0, -4, 0, 16, 16, 32]])
            area_scale = twice_area / 360
        # The cross products preserve the small diagonal of the tangential
        # projector on near-axial faces.
        cross = np.cross(unit[:, None, :], np.eye(3))
        tangent = np.einsum("tik,tjk->tij", cross, cross)
        normal = unit[:, :, None] * unit[:, None, :]
        normal_scale = kn * area_scale
        tangent_scale = kt * area_scale
        if not (np.all(np.isfinite(normal_scale) & (normal_scale > 0))
                and np.all(np.isfinite(tangent_scale) & (tangent_scale > 0))):
            raise ValueError("elastic interface stiffness times area exceeds floating-point range")
        facet = normal_scale[:, None, None] * normal + tangent_scale[:, None, None] * tangent
        _check_directional_resolution(facet, unit, normal_scale, tangent_scale)
        width = 3 * nodes_per_face
        indices = (3 * local[:, :, None] + np.arange(3)).reshape(-1, width)
        self.mass_pattern = mass
        coefficients = sign[:, :, None] * mass * sign[:, None, :]
        blocks = coefficients[:, :, None, :, None] * facet[:, None, :, None, :]
        stiffness = sparse.coo_matrix((blocks.ravel(), (np.repeat(indices, width, axis=1).ravel(),
                                                        np.tile(indices, (1, width)).ravel())),
                                      shape=(count, count)).tocsr()
        # Limit the column stiffness to the softer adjacent solid. A scaled
        # jump then remains resolvable at high interface-to-bulk stiffness.
        self.row_scale = np.min(bulk.diagonal()[endpoints], axis=1)
        spring_scale = stiffness.diagonal()
        if (not np.all(np.isfinite(stiffness.data)) or not np.all(spring_scale > 0.)
                or not np.all(np.isfinite(self.row_scale) & (self.row_scale > 0.))):
            raise ValueError("elastic interface stiffness is outside the resolvable floating-point range")
        self.jump_scale = np.ones(count)
        stiff = spring_scale > self.row_scale
        self.jump_scale[stiff] = self.row_scale[stiff] / spring_scale[stiff]
        if not np.all(self.jump_scale > 0.):
            raise ValueError("elastic interface stiffness contrast exceeds floating-point range")
        force_operator = stiffness.multiply(self.jump_scale).tocsr()
        self.a, self.b = a, b
        self.local, self.sign = local, sign
        scale = self.jump_scale.reshape(-1, 3)[local]
        self.face_law = facet[:, None, :, :] * scale[:, :, None, :]
        self.free_difference = condensed[:, free].tocsr()
        self.unknown = np.diff(self.free_difference.indptr) > 0
        self.offset = self.difference @ translation.ravel()
        self.prescribed_difference = condensed @ prescribed + self.offset
        # At two prescribed copies, subtract the original input values once.
        # Their independently chosen bulk references must not perturb this gap.
        self.prescribed_difference[~self.unknown] = (condensed @ world_prescribed)[~self.unknown]
        self.initial = np.zeros(count)
        # Lift the prescribed gap on soft springs too. This transfers its load
        # directly to the solids, so a tiny elastic deformation is driven by
        # the actual weak spring force rather than cancellation of rigid shifts.
        lift = ~self.unknown | (self.jump_scale == 1.)
        self.initial[lift] = self.prescribed_difference[lift] / self.jump_scale[lift]
        self.remaining = self.prescribed_difference - self.jump_scale * self.initial
        transfer = (self.free_difference.T @ force_operator).tocsr()
        self.fixed_load = transfer @ self.initial
        self.coupling = transfer[:, self.unknown]
        self.compatibility = self.free_difference[self.unknown].multiply(self.row_scale[self.unknown, None])
        self.diagonal = -self.row_scale[self.unknown] * self.jump_scale[self.unknown]
        if not all(np.all(np.isfinite(v)) for v in (self.initial, self.fixed_load, self.diagonal)):
            raise ValueError("prescribed elastic interface displacement or stiffness exceeds floating-point range")

    def matrix(self, free_bulk):
        return sparse.bmat([[free_bulk, self.coupling], [self.compatibility, sparse.diags(self.diagonal)]],
                           format="csc")

    def load(self, free_load):
        return np.r_[free_load - self.fixed_load,
                     -self.row_scale[self.unknown] * self.remaining[self.unknown]]

    def forces(self, scaled_jump):
        jump = scaled_jump.reshape(-1, 3)[self.local] * self.sign[:, :, None]
        traction = np.einsum("taij,taj->tai", self.face_law, jump)
        if self.a.shape[1] == 3:
            loads = -(traction.sum(axis=1, keepdims=True) + traction)
        else:
            loads = -np.einsum("ab,tbj->taj", self.mass_pattern, traction)
        node_force = np.zeros((self.difference.shape[1] // 3, 3))
        np.add.at(node_force, self.a, loads)
        np.add.at(node_force, self.b, -loads)
        return node_force, loads

    def compatibility_error(self, displacement, scaled_jump):
        error = self.difference @ displacement.ravel() + self.offset - self.jump_scale * scaled_jump
        return self.row_scale[self.unknown] * error[self.unknown]

    def compatible(self, displacement, scaled_jump):
        actual = self.difference @ displacement.ravel() + self.offset
        jump = self.jump_scale * scaled_jump
        scale = abs(self.difference) @ np.abs(displacement.ravel()) + np.abs(self.offset)
        tolerance = 1e-9 * np.abs(jump) + 64 * np.finfo(float).eps * scale
        return np.all(np.max(np.abs(actual - jump).reshape(-1, 3), axis=1)
                      <= np.max(tolerance.reshape(-1, 3), axis=1))
