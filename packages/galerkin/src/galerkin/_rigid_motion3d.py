# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Separate admissible infinitesimal rigid motions from bulk deformation."""
from math import sumprod

import numpy as np
from scipy import linalg, sparse

from ._elasticity3d import solid_components


class RigidCoordinates:
    """An invertible basis on the free DOFs, with exact zero stiffness for rigid modes.

    Each allowed rigid motion replaces one nodal coordinate. The remaining
    nodal basis functions vanish at those selected components, so their
    coefficients alone determine strain. Both kinds contribute to mass.
    """

    def __init__(self, mesh, free):
        _, labels = solid_components(mesh)
        free_index = np.full(3 * mesh.num_nodes, -1)
        free_index[free] = np.arange(len(free))
        self.elastic = np.ones(len(free), dtype=bool)
        self.components = []
        entries, rows, columns = [], [], []
        order = np.argsort(labels, kind="stable")
        for nodes in np.split(order, np.flatnonzero(np.diff(labels[order])) + 1):
            ids = 3 * nodes[:, None] + np.arange(3)
            kept = free_index[ids] >= 0
            if not np.any(kept):
                continue
            points = mesh.nodes[nodes] - mesh.nodes[nodes[0]]
            span = np.max(np.abs(points))
            if not np.isfinite(span) or span == 0.:
                raise ValueError("a dynamic solid needs finite extent and mass at each free node")
            # Rotation about the local origin, scaled to displacement units.
            axes = np.tile(np.eye(3), (len(nodes), 1))
            # A binary scale normalizes the coordinates without rounding
            # representable relative positions on tilted or graded meshes.
            normalized = np.ldexp(points, -int(np.frexp(span)[1]))
            rotations = np.cross(normalized[:, None, :], np.eye(3)).reshape(-1, 3)
            modes = np.column_stack((axes, rotations))
            translations = np.flatnonzero(np.all(kept, axis=0))
            other = np.setdiff1d(np.arange(6), translations)
            conditions = modes[~kept.ravel()][:, other]
            if conditions.size:
                # Only six columns; never form a square matrix in the number
                # of prescribed components on a large clamped surface.
                _, singular, vh = linalg.svd(conditions, full_matrices=len(conditions) < len(other))
                tolerance = singular[0] * max(conditions.shape) * np.finfo(float).eps
                null = vh[np.count_nonzero(singular > tolerance):].T
            else:
                null = np.eye(len(other))
            local = modes[kept.ravel()]
            basis = np.column_stack((local[:, translations], local[:, other] @ null))
            nmode = basis.shape[1]
            if not nmode:
                continue
            indices = free_index[ids][kept]
            _, order = linalg.qr(basis.T, mode="r", pivoting=True)
            selected = order[:nmode]
            pilots = indices[selected]
            self.elastic[pilots] = False
            entries.append(basis.ravel())
            rows.append(np.repeat(indices, nmode))
            columns.append(np.tile(pilots, len(indices)))
            self.components.append((indices, ids[kept] % 3, translations, basis, selected))
        self.transform = None
        if entries:
            rigid = sparse.coo_matrix((np.concatenate(entries), (np.concatenate(rows), np.concatenate(columns))),
                                      shape=(len(free), len(free))).tocsr()
            self.transform = (sparse.diags(self.elastic.astype(float)) + rigid).tocsr()
            self.transform.eliminate_zeros()

    def encode(self, physical):
        if self.transform is None:
            return physical
        coordinates = physical.copy()
        for indices, axes, translations, basis, selected in self.components:
            values = physical[indices].copy()
            # Center explicitly representable Cartesian translations first.
            # A large common offset then cannot contaminate recovered strain.
            offsets = []
            for axis in translations:
                on_axis = axes == axis
                offset = values[on_axis][0]
                values[on_axis] -= offset
                offsets.append(offset)
            pilots = basis[selected]
            rigid = linalg.solve(pilots, values[selected])
            deformation = values.copy()
            if np.any(rigid):
                # Form v - B q as one extended-precision dot, including v in
                # the sum. Rounding B q first can hide the pilot solve's error
                # at the pilots yet leave it in other nodal components.
                weights = [1., *(-rigid).tolist()]
                deformation = np.fromiter(
                    (sumprod(weights, [float(value), *row.tolist()]) for value, row in zip(values, basis)),
                    dtype=float, count=len(values))
                pilot_error = deformation[selected]
                if np.any(pilot_error):
                    correction = linalg.solve(pilots, pilot_error)
                    # Apply the small correction to the small residual before
                    # rounding the rigid coefficients back to nodal precision.
                    deformation -= basis @ correction
                    rigid += correction
            # A field constructed from an infinitesimal spin can differ from
            # its rigid reconstruction by a few rounded products. Amplifying
            # that residual by a very large stiffness or stiffness damping
            # produces spurious stress or acceleration. Accept a rigid fit
            # only when the *entire body's centered field* is indistinguishable
            # at its arithmetic precision. Preserve all resolved deformations.
            magnitude = np.max(np.abs(values) + np.abs(basis) @ np.abs(rigid))
            if np.max(np.abs(deformation)) <= 32 * np.finfo(float).eps * magnitude:
                deformation.fill(0.)
            coordinates[indices] = deformation
            rigid[:len(translations)] += offsets
            coordinates[indices[selected]] = rigid
        return coordinates

    def physical(self, coordinates):
        return coordinates if self.transform is None else self.transform @ coordinates

    def load(self, force):
        return force if self.transform is None else self.transform.T @ force
