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

    def _weighted_values(self):
        """(T, Q, 6) rho w_q N_i from the current weights_rho (subclasses such as galerkin.level_set reset it)."""
        return self.weights_rho[..., None] * self.p2_values[None]

    def _fields(self, u):
        """Velocity (T, Q, 2) and its gradient (T, Q, 2, 2) [component, derivative] at the quadrature points."""
        cells = self.space.cells
        uc = np.stack([u[:self.n2][cells], u[self.n2:][cells]], axis=-1)   # (T, 6, 2)
        w = np.matmul(self.p2_values, uc)                                  # (Q, 6) @ (T, 6, 2)
        grad = np.swapaxes(np.matmul(np.swapaxes(self.gradients, 2, 3), uc[:, None]), 2, 3)   # [t, q, c, d]
        return w, grad

    def _matrix(self, blocks):
        cells, n2 = self.space.cells, self.n2
        rows, cols, vals = [], [], []
        for (c, d), block in blocks.items():
            rows.append((np.repeat(cells, 6, axis=1) + c * n2).ravel())
            cols.append((np.tile(cells, (1, 6)) + d * n2).ravel())
            vals.append(block.ravel())
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), (2 * n2, 2 * n2))

    def oseen(self, u):
        """C(w) with w = u: entries int rho N_i (w . grad N_j), the same on both velocity components.

        The last matrix is kept: a step's residual and the next step's system take it at the same u. Callers must
        not change it, and a new density comes as a new weights_rho array (galerkin.level_set)."""
        if (self._convection is not None and self._convection[0] is self.weights_rho
                and np.array_equal(self._convection[1], u)):
            return self._convection[2]
        w, _grad = self._fields(u)
        advect = np.matmul(self.gradients, w[..., None])[..., 0]                 # (T, Q, 6): w . grad N_j
        local = np.matmul(np.swapaxes(self._weighted_values(), 1, 2), advect)  # sum_q rho w_q N_i (w . grad N_j)
        C = self._matrix({(0, 0): local, (1, 1): local})
        self._convection = (self.weights_rho, u.copy(), C)
        return C

    def newton_part(self, u):
        """N(u): the derivative of c(w; u, v) in w at w = u, entries int rho N_i N_j du_c/dx_d."""
        _w, grad = self._fields(u)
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
        scale = (abs(self.A) @ np.abs(u) + abs(C) @ np.abs(u) + abs(self.B.T) @ np.abs(pressure) + np.abs(self.load))
        parts = [momentum[free], self.B @ u + (multiplier * self.mean if gauge else 0.0)]
        scales = [scale[free], abs(self.B) @ np.abs(u) + (abs(multiplier) * self.mean if gauge else 0.0)]
        if gauge:
            parts.append(np.array([self.mean @ pressure]))
            scales.append(np.array([self.mean @ np.abs(pressure)]))
        self.defect, self.estimate = (parts[0], parts[1], float(parts[2][0]) if gauge else 0.0), None
        self.terms = scales[0], scales[1]
        return _flow_residual.normalized(parts, scales)
