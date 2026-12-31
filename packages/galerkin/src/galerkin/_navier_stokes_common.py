# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D Taylor–Hood Navier–Stokes system behind galerkin.navier_stokes and galerkin.transient_navier_stokes:
the Stokes system of galerkin._stokes_common with the mass density, the convection operator C(w), its Newton
part and the normalized residual.

Package-private: both solvers import it so that neither reads the other's private names. Moved unchanged
from galerkin.navier_stokes.
"""
import numpy as np
import scipy.sparse as sp

from . import _flow_residual
from . import _stokes_common as _stokes
from .core.materials import region_property


def summed_pattern(rows, cols, size):
    """(indices, indptr, gather) of the CSR matrix (size, size) of the triplets at (rows, cols): its values are
    ``gather`` @ the triplets' values. Each entry adds its values in the order in which SciPy's conversion from triplets
    adds them, so the matrix has the bits of that conversion without sorting the triplets again, but for the sign of a
    zero: an entry that adds only -0.0 is 0.0."""
    ones, shape = np.ones(len(rows)), (size, size)
    whole = sp.csr_matrix((ones, (rows, cols)), shape)                 # its values count the triplets of each entry
    order = np.argsort(rows, kind="stable")                            # the triplets row by row
    starts = np.concatenate([[0], np.cumsum(np.bincount(rows, minlength=size))])
    triplets = sp.csr_matrix((order.astype(float), cols[order], starts), shape)
    triplets.sort_indices()
    ends = np.concatenate([[0], np.cumsum(whole.data.astype(np.int64))])
    gather = sp.csr_matrix((ones, triplets.data.astype(np.int64), ends), (whole.nnz, len(rows)))
    return whole.indices, whole.indptr, gather


class NavierStokes(_stokes.Stokes):
    solver = "Navier–Stokes"

    def __init__(self, mesh, density, viscosity, prescribed, traction, force, axisymmetric=False):
        super().__init__(mesh, viscosity, prescribed, traction, force, axisymmetric)
        rho = region_property(mesh, density, "mass_density")
        rho = np.broadcast_to(np.asarray(rho, dtype=float), (len(self.t),)).copy()
        if np.any(rho < 0):
            raise ValueError("mass_density must be >= 0 (0 is Stokes flow)")
        self.rho = rho
        self.weights_rho = self.weights * rho[:, None]                   # (T, Q)
        self._convection = None                                          # oseen's last weights, velocity and matrix
        self._weighted = None                                            # _weighted_values' last weights and values
        self._patterns, self._absolutes = {}, {}                         # see _matrix and _absolute

    def _weighted_values(self):
        """(T, Q, 6) rho w_q N_i from the current weights_rho (subclasses such as galerkin.level_set reset it). Kept
        until weights_rho is another array: callers must not change it."""
        if self._weighted is None or self._weighted[0] is not self.weights_rho:
            self._weighted = (self.weights_rho, self.weights_rho[..., None] * self.p2_values[None])
        return self._weighted[1]

    def _local(self, u):
        """The velocity (T, 6, 2) at the triangles' dofs."""
        cells = self.space.cells
        return np.stack([u[:self.n2][cells], u[self.n2:][cells]], axis=-1)

    def _velocity(self, local):
        """The velocity (T, Q, 2) at the quadrature points."""
        return np.matmul(self.p2_values, local)                            # (Q, 6) @ (T, 6, 2)

    def _gradient(self, local):
        """The velocity gradient (T, Q, 2, 2) [component, derivative] at the quadrature points."""
        return np.swapaxes(np.matmul(np.swapaxes(self.gradients, 2, 3), local[:, None]), 2, 3)

    def _fields(self, u):
        """Velocity (T, Q, 2) and its gradient (T, Q, 2, 2) [component, derivative] at the quadrature points."""
        local = self._local(u)
        return self._velocity(local), self._gradient(local)

    def _pattern(self, blocks):
        """``summed_pattern`` of the matrix with these (c, d) blocks."""
        cells, n2 = self.space.cells, self.n2
        rows = np.concatenate([(np.repeat(cells, 6, axis=1) + c * n2).ravel() for c, _d in blocks])
        cols = np.concatenate([(np.tile(cells, (1, 6)) + d * n2).ravel() for _c, d in blocks])
        return summed_pattern(rows, cols, 2 * n2)

    def _matrix(self, blocks):
        """The (2 n2, 2 n2) CSR matrix of the element matrices {(c, d): (T, 6, 6)}."""
        key = tuple(blocks)
        if key not in self._patterns:
            self._patterns[key] = self._pattern(key)
        indices, indptr, gather = self._patterns[key]
        data = gather @ np.concatenate([block.ravel() for block in blocks.values()])
        return sp.csr_matrix((data, indices.copy(), indptr.copy()), (2 * self.n2, 2 * self.n2))

    def _absolute(self, name):
        """|M| of the matrix M that attribute ``name`` holds, kept until the attribute is another matrix."""
        matrix = getattr(self, name)
        if name not in self._absolutes or self._absolutes[name][0] is not matrix:
            self._absolutes[name] = (matrix, abs(matrix))
        return self._absolutes[name][1]

    def oseen(self, u):
        """C(w) with w = u: entries int rho N_i (w . grad N_j), the same on both velocity components.

        The last matrix is kept: a step's residual and the next step's system take it at the same u. Callers must
        not change it, and a new density comes as a new weights_rho array (galerkin.level_set)."""
        if (self._convection is not None and self._convection[0] is self.weights_rho
                and np.array_equal(self._convection[1], u)):
            return self._convection[2]
        w = self._velocity(self._local(u))
        advect = np.matmul(self.gradients, w[..., None])[..., 0]                 # (T, Q, 6): w . grad N_j
        local = np.matmul(np.swapaxes(self._weighted_values(), 1, 2), advect)  # sum_q rho w_q N_i (w . grad N_j)
        C = self._matrix({(0, 0): local, (1, 1): local})
        self._convection = (self.weights_rho, u.copy(), C)
        return C

    def newton_part(self, u):
        """N(u): the derivative of c(w; u, v) in w at w = u, entries int rho N_i N_j du_c/dx_d."""
        grad = self._gradient(self._local(u))
        weighted = self._weighted_values()
        blocks = {}
        for c in range(2):
            for d in range(2):
                scaled = weighted * grad[..., c, d][..., None]                       # (T, Q, 6)
                blocks[c, d] = np.matmul(np.swapaxes(scaled, 1, 2), self.p2_values)
        return self._matrix(blocks)

    def residual(self, u, pressure, multiplier, gauge, free):
        """The normalized residual of the nonlinear system: momentum at the free velocity dofs, continuity and the
        gauge, each relative to its own scale (galerkin._flow_residual)."""
        C = self.oseen(u)
        momentum = self.A @ u + C @ u + self.B.T @ pressure - self.load
        scale = (self._absolute("A") @ np.abs(u) + abs(C) @ np.abs(u) + self._absolute("B").T @ np.abs(pressure)
                 + np.abs(self.load))
        parts = [momentum[free], self.B @ u + (multiplier * self.mean if gauge else 0.0)]
        scales = [scale[free], self._absolute("B") @ np.abs(u) + (abs(multiplier) * self.mean if gauge else 0.0)]
        if gauge:
            parts.append(np.array([self.mean @ pressure]))
            scales.append(np.array([self.mean @ np.abs(pressure)]))
        self.defect, self.estimate = (parts[0], parts[1], float(parts[2][0]) if gauge else 0.0), None
        self.terms = scales[0], scales[1]
        return _flow_residual.normalized(parts, scales)
