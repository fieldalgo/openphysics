# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The gradients inside the conductors in 3D transient eddy currents on edge elements.

Package-private; used by galerkin.transient_eddy_current3d and circuit_eddy_current3d. A gradient has no curl, so of the step
matrix ``K + c M_sigma`` only ``c M_sigma`` fixes that part of the vector potential in a conductor. Where the conductivity or
``c`` is very small a solve of the whole matrix leaves it to the rounding of ``K``, and with it the electric field and the losses.
"""
import warnings

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

from .core.solve import spd_factor

#: the most that the net current at a node of a conductor may miss, of the terms it is summed from there
LIMIT = 1e-10
#: a ratio of the conductivities in one conductor above which a solution is not trusted without a word
CONTRAST = 1e12
#: gradients this much larger than the solution they are taken out of leave their rounding in the rest of it
_LARGE = 1e3


class ConductorPotentialWarning(UserWarning):
    """The electric field in a conductor could not be computed to its digits; currents and flux densities are not affected."""


def settled(load, matrix, solve, correct, clean, checked, edges=None):
    """The solution of ``matrix x = load`` with its gradients in the conductors from ``correct``.

    ``checked(x)`` returns ``x`` or raises; what ``solve`` gives may pass it, or what is returned. Where the gradients that
    ``correct`` took out were far larger than what stays, their rounding is in the rest, which is solved for again from the
    residual; ``clean`` takes out of that the rounding that would bring them back. ``edges``: how many of the first unknowns are
    the field's (all)."""
    first = solve(load)
    x = correct(first)
    if x is first:
        return checked(x)
    solved, last = first, x
    for _ in range(3):
        if np.all(np.abs(first - x)[:edges].max(axis=0, initial=0.0) <= _LARGE*np.abs(x)[:edges].max(axis=0, initial=0.0)):
            break
        first = solve(clean(load - matrix @ x))
        x = correct(x + first)
    if not np.all(np.isfinite(x)):
        x = last
    try:
        checked(solved)
    except ValueError:
        checked(x)
    return x


class Gradients:
    """The part of the edge values that only ``c M`` determines: gradients inside the conductors.

    A gradient that is 0 on the held edges has no curl, so ``K`` times it is 0 and the equation ``(K + c M) a = b`` tested with
    it reads ``c G^T M a = G^T b``. Where ``c M`` is smaller than the rounding of ``K`` the solve of the whole matrix leaves
    this part to rounding. ``corrected`` measures it without ``K`` and, where it is off, solves for it alone: a potential
    problem on the conductors' nodes, with one factor for every ``c``."""

    def __init__(self, space, mass, free):
        held = np.setdiff1d(np.arange(space.num_edges), free)
        n = space.mesh.num_nodes
        ends = space.edges[held]
        _, group = connected_components(sp.coo_array((np.ones(len(held)), (ends[:, 0], ends[:, 1])), shape=(n, n)), directed=False)
        count, rows = int(group.max()) + 1, np.arange(len(free))
        start, end = group[space.edges[free, 0]], group[space.edges[free, 1]]
        gradient = sp.coo_array((np.r_[np.ones(len(free)), -np.ones(len(free))], (np.r_[rows, rows], np.r_[end, start])),
                                shape=(len(free), count)).tocsr()
        gradient.sum_duplicates()
        gradient.eliminate_zeros()
        block = mass[free][:, free]
        conductance = (gradient.T @ block @ gradient).tocsr()
        used = np.flatnonzero(conductance.diagonal() > 0)
        _, part = connected_components(conductance[used][:, used], directed=False)
        # A potential is free up to one constant per part. The group left out is the one of the largest conductance: its net
        # current is what the others leave, and beside its own terms that of a poor conductor in the part would not be seen.
        order = np.argsort(-conductance.diagonal()[used], kind="stable")
        _, first = np.unique(part[order], return_index=True)
        self.kept = np.delete(used, order[first])
        self.gradient = gradient[:, self.kept]
        self.block, self.size = block, abs(block)
        self.test, self.test_size = self.gradient.T.tocsr(), abs(self.gradient).T.tocsr()
        self.matrix, self.lu = conductance[self.kept][:, self.kept].tocsc(), None
        self.unresolved = 0.0

    def flow(self, load):
        """``G^T load``, 0 at the nodes where it is the rounding of its terms. In a conductor of one conductivity the current of
        the unit voltage enters no node, and with a large voltage and a long step its rounding would hide the potential."""
        flow = self.test @ load
        return np.where(np.abs(flow) <= LIMIT*(self.test_size @ np.abs(load)), 0.0, flow)

    def _left(self, c, x, load):
        """``G^T b - c G^T M x`` and the largest share it has, at a node, of the terms it is summed from there. By node,
        since a poor conductor beside a good one is as wrong as it would be alone."""
        left = load - c*(self.test @ (self.block @ x))
        size = c*(self.test_size @ (self.size @ np.abs(x))) + np.abs(load)
        return left, float(np.max(np.abs(left)/np.maximum(size, np.finfo(float).tiny)))

    def corrected(self, c, x, load):
        """``x`` with the gradients in the conductors that ``load``, ``G^T b``, asks for; ``x`` itself where it has them."""
        if not len(self.kept) or not np.all(np.isfinite(x)):
            return x
        for _ in range(4):
            left, share = self._left(c, x, load)
            if share <= LIMIT:
                return x
            if self.lu is None:
                self.lu = spd_factor(splu, self.matrix)
            x = x + self.gradient @ (self.lu.solve(left)/c)
        self.unresolved = max(self.unresolved, self._left(c, x, load)[1])
        return x

    def clean(self, residual):
        """``residual`` without what the gradients see of it, which ``corrected`` has made 0 but for rounding."""
        return residual - self.block @ (self.gradient @ self.lu.solve(self.test @ residual))

    def warn(self, mesh, sigma, level):
        """Say what was not resolved, or cannot be known to be, at the caller ``level`` frames up."""
        if self.unresolved > LIMIT:
            warnings.warn(
                f"the electric field in the conductors is only good to about {self.unresolved:.2g} of itself, and the vector "
                "potential and the Joule power with it: their conductivity spans too many decades, or the mesh has extreme "
                "element sizes. Currents and flux densities are not affected", ConductorPotentialWarning, stacklevel=level)
        ratio = contrast(mesh, sigma)
        if ratio > CONTRAST:
            warnings.warn(
                f"conductors that touch have conductivities {ratio:.2g} times apart: above {CONTRAST:.0g} the electric field, the "
                "currents and the Joule power in them can be wrong without another sign", ConductorPotentialWarning, stacklevel=level)


class Steps(Gradients):
    """The same for steps whose circuit unknowns are the voltages of current-driven conductors.

    With ``E = hist - c x - d V`` the equations ask for ``G^T M E = 0`` at the conductors' nodes, and ``d_j^T M E = -I_j`` for a
    conductor driven by the current ``I_j``: no term of ``K``, whatever the iron, and none of a coil, whose current has no
    divergence. The unknowns ``c phi`` and the voltages' change have one symmetric positive definite matrix for every ``c``."""

    def __init__(self, space, mass, free, unit, current_driven):
        super().__init__(space, mass, free)
        self.free, self.mass, self.magnitude, self.unit, self.driven = free, mass, abs(mass), unit, list(current_driven)
        full = sp.coo_array((np.ones(len(free)), (free, np.arange(len(free)))), shape=(space.num_edges, len(free))).tocsr()
        driving = mass @ unit
        self.driving = driving[free]
        self.voltage = np.vstack([self.flow(driving[free]), unit[:, self.driven].T @ driving])     # the currents of unit voltages
        basis = sp.hstack([full @ self.gradient, sp.csr_array(unit[:, self.driven])], format="csr")
        self.basis_test, self.basis_size = basis.T.tocsr(), abs(basis).T.tocsr()
        ports = self.voltage[:, self.driven]
        n = len(self.kept)
        self.matrix = sp.block_array([[self.matrix, sp.csr_array(ports[:n])], [sp.csr_array(ports[:n].T), sp.csr_array(ports[n:])]],
                                     format="csc") if self.driven else self.matrix

    def _off(self, c, x, history, voltage, current):
        """The currents that are left, and the largest share of the terms they are summed from."""
        left = self.basis_test @ (self.mass @ (history - c*x)) - self.voltage @ voltage
        size = self.basis_size @ (self.magnitude @ (c*np.abs(x) + np.abs(history))) + np.abs(self.voltage) @ np.abs(voltage)
        left[len(self.kept):] += current[self.driven]
        size[len(self.kept):] += np.abs(current[self.driven])
        return left, float(np.max(np.abs(left)/np.maximum(size, np.finfo(float).tiny)))

    def step(self, c, x, history, voltage, current):
        """``(x, voltage)`` with the gradients in the conductors that the step's equations ask for; themselves where they have them."""
        if not self.matrix.shape[0] or not (np.all(np.isfinite(x)) and np.all(np.isfinite(voltage))):
            return x, voltage
        for _ in range(4):
            left, share = self._off(c, x, history, voltage, current)
            if share <= LIMIT:
                return x, voltage
            if self.lu is None:
                self.lu = spd_factor(splu, self.matrix)
            change = self.lu.solve(left)
            x, voltage = x.copy(), voltage.copy()
            x[self.free] += self.gradient @ (change[:len(self.kept)]/c)
            voltage[self.driven] += change[len(self.kept):]
        self.unresolved = max(self.unresolved, self._off(c, x, history, voltage, current)[1])
        return x, voltage

    def clean(self, residual):
        """As ``Gradients.clean``, of the rows of the edges, the current-driven conductors and the rest, in this order."""
        n, inner = len(self.free), len(self.kept)
        ports = slice(n, n + len(self.driven))
        change = self.lu.solve(np.concatenate([self.test @ residual[:n], residual[ports]]))
        out = residual.copy()
        out[:n] -= self.block @ (self.gradient @ change[:inner]) + self.driving[:, self.driven] @ change[inner:]
        out[ports] = 0.0
        return out


def contrast(mesh, sigma):
    """The largest ratio of the conductivities of tetrahedra in one connected conductor (1 without one)."""
    metal = np.flatnonzero(sigma > 0)
    if not len(metal):
        return 1.0
    tets, n = mesh.tets[metal], mesh.num_nodes
    pairs = np.concatenate([tets[:, [0, k]] for k in (1, 2, 3)])
    count, label = connected_components(sp.coo_array((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n)), directed=False)
    low, high = np.full(count, np.inf), np.zeros(count)
    np.minimum.at(low, label[tets[:, 0]], sigma[metal])
    np.maximum.at(high, label[tets[:, 0]], sigma[metal])
    held = high > 0
    with np.errstate(over="ignore"):
        return float(np.max(high[held]/low[held]))
