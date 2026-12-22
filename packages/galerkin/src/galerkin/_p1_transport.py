# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, consistent units: P1 triangle geometry, quadrature and SUPG helpers shared by the
transport modules.

All quantities are SI. Nothing here knows a physics: it gives barycentric gradients, element matrices with
a tensor coefficient, the edge-midpoint volume rule (exact for quadratics, so it reproduces the consistent
P1 mass matrix), the 3-point Gauss rule on edges, the streamline length and the SUPG parameter.
"""
import numpy as np


def _einsum(*operands):
    """``numpy.einsum`` with contraction-order optimisation (multi-operand forms are otherwise unblocked loops)."""
    return np.einsum(*operands, optimize=True)

#: P1 shape values at the three edge midpoints of a triangle, rows (0,1), (1,2), (2,0); weights area/3 each
MIDPOINT_SHAPES = np.array([[0.5, 0.5, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5]])
#: 3-point Gauss rule on [0, 1]: positions and weights (times the edge length)
GAUSS_EDGE_POINTS = np.array([0.5 - np.sqrt(0.15), 0.5, 0.5 + np.sqrt(0.15)])
GAUSS_EDGE_WEIGHTS = np.array([5.0, 8.0, 5.0]) / 18.0


class Triangles:
    """Geometry of a P1 triangulation: ``nodes (N, 2)``, ``triangles (T, 3)`` counter-clockwise."""

    def __init__(self, nodes, triangles):
        self.nodes = np.asarray(nodes, dtype=float)
        self.triangles = np.asarray(triangles, dtype=np.int64)
        p = self.nodes[self.triangles]                                   # (T, 3, 2)
        d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
        det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
        if np.any(det <= 0):
            raise ValueError("triangles must be counter-clockwise with positive area")
        self.area = 0.5 * det
        inv = np.empty((len(det), 2, 2))
        inv[:, 0, 0], inv[:, 0, 1] = d2[:, 1] / det, -d2[:, 0] / det
        inv[:, 1, 0], inv[:, 1, 1] = -d1[:, 1] / det, d1[:, 0] / det
        g1, g2 = inv[:, 0], inv[:, 1]                                    # grads of lambda_1, lambda_2
        self.gradients = np.stack([-(g1 + g2), g1, g2], axis=1)          # (T, 3, 2)
        self.centroids = p.mean(axis=1)
        self.midpoints = 0.5 * (p + np.roll(p, -1, axis=1))              # (T, 3, 2): edges (0,1), (1,2), (2,0)

    def stiffness(self, tensor):
        """``area G D G^T`` per triangle, ``tensor (T, 2, 2)``: ``(T, 3, 3)``."""
        g = self.gradients
        return self.area[:, None, None] * _einsum("tai,tij,tbj->tab", g, tensor, g)

    def mass(self):
        """The consistent P1 mass ``area/12 (1 + I)``: ``(T, 3, 3)``."""
        return self.area[:, None, None] / 12.0 * (np.ones((3, 3)) + np.eye(3))

    def at_midpoints(self, nodal):
        """Values of a nodal field (N, ...) at the three edge midpoints of every triangle: (T, 3, ...)."""
        v = np.asarray(nodal)[self.triangles]
        return _einsum("qa,ta...->tq...", MIDPOINT_SHAPES, v)


def streamline_length(gradients, velocity):
    """``2|u| / sum_a |u . grad lambda_a|`` per element (the element's extent along ``u``); 0 where u = 0."""
    speed = np.linalg.norm(velocity, axis=-1)
    projections = np.abs(_einsum("tai,ti->ta", gradients, velocity)).sum(axis=1)
    out = np.zeros_like(speed)
    moving = projections > 0
    out[moving] = 2 * speed[moving] / projections[moving]
    return out


def supg_tau(speed, length, diffusivity, reaction):
    """``tau = (tau_adv^-2 + sigma^2)^(-1/2)``, ``tau_adv = h/(2|u|) (coth Pe - 1/Pe)``, ``Pe = |u| h / (2 D)``.

    All arguments are per element (same shape). The series ``Pe/3 - Pe^3/45`` replaces ``coth Pe - 1/Pe``
    below Pe = 1e-3. Where ``|u| = 0`` the SUPG weight ``u . grad w`` vanishes, and tau is returned as 0.
    Returns ``(tau, Pe)``.
    """
    speed, length, diffusivity, sigma = (np.asarray(a, dtype=float) for a in
                                         np.broadcast_arrays(speed, length, diffusivity, reaction))
    moving = (speed > 0) & (length > 0)
    pe = np.where(moving, speed * length / (2 * diffusivity), 0.0)
    safe = np.where(pe > 0, pe, 1.0)
    xi = np.where(pe < 1e-3, pe / 3 - pe ** 3 / 45, 1 / np.tanh(safe) - 1 / safe)
    tau_adv = np.where(moving, length / (2 * np.where(moving, speed, 1.0)) * xi, 1.0)
    tau = np.where(moving, (tau_adv ** -2.0 + sigma ** 2) ** -0.5, 0.0)
    return tau, pe
