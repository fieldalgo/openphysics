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
from scipy.sparse.linalg import LinearOperator, cg
from .core.solve import splu

from . import _mesh_holes3d
from .core.solve import spd_factor

#: the most that the net current at a node of a conductor may miss, of the terms it is summed from there
LIMIT = 1e-12
#: what of a load at a node is the rounding of its terms
ROUNDING = 1e-10
#: a ratio of the conductivities in one conductor above which a solution is not trusted without a word
CONTRAST = 1e12
#: the rounding of a product of the matrix and a solution, in units of the sum of its terms
_PRODUCT = 8
#: the rounding of the terms the vector potential is summed from, over the potential, above which it is not given without a word
SUM_ROUNDING = 1e-9
#: and over the largest flux density
FLUX_ROUNDING = 1e-6
#: and above which the flux density is computed again without the gradients (``Density``)
_AGAIN = 1e-9
#: the same of the electric field in the conductors, and of the voltages of the coils, which nothing else would tell
_FIELD_ROUNDING, _VOLTAGE_ROUNDING = 1e-6, 1e-7
#: gradients this much larger than the solution they are taken out of leave their rounding in the rest of it
_LARGE = 1e3


class ConductorPotentialWarning(UserWarning):
    """The electric field in a conductor, or the flux density beside a potential that is almost only a gradient there, could not
    be computed to its digits."""


def residual_share(matrix, x, load, edges=None):
    """How much of what is allowed the residual of a corrected solution ``x`` of ``matrix x = load`` uses, in the rows of the first
    ``edges`` unknowns, the field's (all): the limit of ``_mesh_holes3d`` for the size of the load and of what the other unknowns
    drive there, and the rounding of the product. A gradient in ``x`` has no curl, but one far larger than the rest is rounded."""
    if not np.all(np.isfinite(x)):
        return np.inf
    rows = matrix.tocsr()[:edges]
    magnitude, n = abs(rows), rows.shape[0]
    left = np.linalg.norm(rows @ x - load[:edges], axis=0)
    size = np.linalg.norm(np.abs(load[:edges]) + magnitude[:, n:] @ np.abs(x[n:]), axis=0)
    allowed = _mesh_holes3d.RESIDUAL*size + _PRODUCT*np.finfo(float).eps*np.linalg.norm(magnitude @ np.abs(x), axis=0)
    return float(np.max(left/np.maximum(allowed, np.finfo(float).tiny)))


def refined(matrix, magnitude, x, load, solve, correct, edges):
    """``x`` of ``matrix x = load``, solved for again from its residual where the rows of the first ``edges`` unknowns, the field's,
    are off together, or one of the circuit's after them alone, by more than ``LIMIT`` of their own terms (``magnitude``: the absolute
    matrix). A solve is accurate beside its largest numbers: the voltage of a coil in series with a large resistance hides
    the field, and a large potential in a conductor the current of a coil."""
    def off(x):
        left, size = np.abs(load - matrix @ x), magnitude @ np.abs(x) + np.abs(load)
        field = np.linalg.norm(left[:edges])/max(np.linalg.norm(size[:edges]), np.finfo(float).tiny)
        return np.append(left[edges:]/np.maximum(size[edges:], np.finfo(float).tiny), field)
    if not np.all(np.isfinite(x)):
        return x
    share = off(x)
    for _ in range(4):
        if np.max(share) <= LIMIT:
            break
        better = correct(x + solve(load - matrix @ x))
        less = off(better)
        if not np.max(less) < np.max(share) or np.any(less > np.maximum(share, LIMIT)) or residual_share(matrix, better, load, edges) > max(1.0, residual_share(matrix, x, load, edges)):
            break
        x, share = better, less
    return x


def settled(load, matrix, solve, correct, clean, checked, edges=None):
    """The solution of ``matrix x = load`` with its gradients in the conductors from ``correct``.

    ``checked(x)`` returns ``x`` or raises, and judges what ``correct`` leaves as it is. A corrected solution is judged by its own
    residual (``residual_share``). Where the gradients that ``correct`` took out were far larger than what stays, their rounding is
    in the rest, which is solved for again from the residual, as long as that lowers it; ``clean`` takes out of it the rounding that
    would bring the gradients back. ``edges``: how many of the first unknowns are the field's (all)."""
    first = solve(load)
    x = correct(first)
    if x is first:
        return checked(x)
    share = residual_share(matrix, x, load, edges)
    for _ in range(3):
        if np.all(np.abs(first - x)[:edges].max(axis=0, initial=0.0) <= _LARGE*np.abs(x)[:edges].max(axis=0, initial=0.0)):
            break
        first = x + solve(clean(load - matrix @ x))
        better = correct(first)
        less = residual_share(matrix, better, load, edges)
        if not less < share:
            break
        x, share = better, less
    if share > 1:
        checked(x)
        raise ValueError(f"the field was solved to {share:.3g} times the residual that is accepted: the matrix is singular or nearly "
                         "so; check the conductivities, the time step and the mesh for extreme values")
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
        self.nodal = self.matrix
        self.unresolved = 0.0

    def flow(self, load):
        """``G^T load``, 0 at the nodes where it is the rounding of its terms. In a conductor of one conductivity the current of
        the unit voltage enters no node, and with a large voltage and a long step its rounding would hide the potential."""
        flow = self.test @ load
        return np.where(np.abs(flow) <= ROUNDING*(self.test_size @ np.abs(load)), 0.0, flow)

    def coil_flow(self, loads):
        """``G^T loads`` of stranded coils. Their current flows outside the conductors, so it is the rounding of the largest terms,
        and 0 here, but where a coil runs from one flux wall to another and the conductors between these walls lead it back."""
        flow = self.test @ loads
        terms = np.max(self.test_size @ np.abs(loads), axis=0, initial=0.0)
        return np.where(np.abs(flow) <= ROUNDING*terms, 0.0, flow)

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
                "element sizes", ConductorPotentialWarning, stacklevel=level)
        ratio = contrast(mesh, sigma)
        if ratio > CONTRAST:
            warnings.warn(
                f"conductors that touch have conductivities {ratio:.2g} times apart: above {CONTRAST:.0g} the electric field, the "
                "currents and the Joule power in them can be wrong without another sign", ConductorPotentialWarning, stacklevel=level)


class Steps(Gradients):
    """The same for steps whose circuit unknowns are the voltages of current-driven conductors and the currents of coils.

    With ``E = hist - c x - d V`` the equations ask for ``G^T M E + G^T b I_c = 0`` at the conductors' nodes, and
    ``d_j^T M E = -I_j`` for a conductor driven by the current ``I_j``: no term of ``K``, whatever the iron, and one of the coils
    ``b`` only where these run between flux walls (``coil_flow``). The unknowns ``c phi`` and the voltages' change have one
    symmetric positive definite matrix for every ``c``. The current of such a coil on a voltage ``V_c = R I_c - b^T (hist - c x)``
    changes with them, and is eliminated from it. ``shared`` holds
    the common part of voltages that have none (_return_path) at 0."""

    def __init__(self, space, mass, free, unit, current_driven, loads, voltage_driven, resistance, shared=0.0):
        super().__init__(space, mass, free)
        self.free, self.mass, self.magnitude, self.unit, self.driven = free, mass, abs(mass), unit, list(current_driven)
        full = sp.coo_array((np.ones(len(free)), (free, np.arange(len(free)))), shape=(space.num_edges, len(free))).tocsr()
        driving = mass @ unit
        self.driving, self.loads, self.resistance = driving[free], loads, resistance
        self.voltage = np.vstack([self.flow(driving[free]), unit[:, self.driven].T @ driving])     # the currents of unit voltages
        self.coils = self.coil_flow(loads[free])
        self.across = [k for k in voltage_driven if np.any(self.coils[:, k])]
        self.rows = [list(voltage_driven).index(k) for k in self.across]
        basis = sp.hstack([full @ self.gradient, sp.csr_array(unit[:, self.driven])], format="csr")
        self.basis_test, self.basis_size = basis.T.tocsr(), abs(basis).T.tocsr()
        ports = self.voltage[:, self.driven].copy()
        n = len(self.kept)
        ports[n:] += shared
        if self.across:
            through = sp.csr_array(self.coils[:, self.across])
            self.matrix = (self.matrix + through @ sp.diags_array(1/resistance[self.across]) @ through.T).tocsc()
        self.matrix = sp.block_array([[self.matrix, sp.csr_array(ports[:n])], [sp.csr_array(ports[:n].T), sp.csr_array(ports[n:])]],
                                     format="csc") if self.driven else self.matrix

    def _off(self, c, x, history, voltage, current, amps, volts):
        """The currents that are left, the voltages left of the coils ``across``, and the largest share of either of the terms
        it is summed from."""
        n = len(self.kept)
        left = self.basis_test @ (self.mass @ (history - c*x)) - self.voltage @ voltage
        size = self.basis_size @ (self.magnitude @ (c*np.abs(x) + np.abs(history))) + np.abs(self.voltage) @ np.abs(voltage)
        left[n:] += current[self.driven]
        size[n:] += np.abs(current[self.driven])
        left[:n] += self.coils @ amps
        size[:n] += np.abs(self.coils) @ np.abs(amps)
        loads, drop = self.loads[:, self.across], self.resistance[self.across]*amps[self.across]
        short = volts[self.across] - drop + loads.T @ (history - c*x)
        span = np.abs(volts[self.across]) + np.abs(drop) + np.abs(loads).T @ (c*np.abs(x) + np.abs(history))
        share = np.concatenate([np.abs(left), np.abs(short)])/np.maximum(np.concatenate([size, span]), np.finfo(float).tiny)
        return left, short, float(np.max(share))

    def _solved(self, left, short):
        """The changes ``(c phi, the voltages)`` together, and of the coils' currents, that take up what is left."""
        if self.lu is None:
            self.lu = spd_factor(splu, self.matrix)
        n, through, r = len(self.kept), self.coils[:, self.across], self.resistance[self.across]
        if self.across:
            left = left.copy()
            left[:n] += through @ (short/r)
        change = self.lu.solve(left)
        return change, (short - through.T @ change[:n])/r

    def step(self, c, x, history, voltage, current, amps, volts):
        """``(x, voltage, amps)`` with the gradients in the conductors that the step's equations ask for; themselves where they
        have them. ``amps`` and ``volts``: the currents and voltages of the coils."""
        if not self.matrix.shape[0] or not all(np.all(np.isfinite(v)) for v in (x, voltage, amps)):
            return x, voltage, amps
        for _ in range(4):
            left, short, share = self._off(c, x, history, voltage, current, amps, volts)
            if share <= LIMIT:
                return x, voltage, amps
            change, more = self._solved(left, short)
            x, voltage, amps = x.copy(), voltage.copy(), amps.copy()
            x[self.free] += self.gradient @ (change[:len(self.kept)]/c)
            voltage[self.driven] += change[len(self.kept):]
            amps[self.across] += more
        self.unresolved = max(self.unresolved, self._off(c, x, history, voltage, current, amps, volts)[2])
        return x, voltage, amps

    def warn_rounding(self, c, a, e, conducting, voltage, amps, driven, level):
        """Say when the terms that the electric field ``e`` on the ``conducting`` edges, or the ``voltage`` of the coils, is summed
        from are so much larger that their rounding shows; ``c``: the largest coefficient of a step,
        ``amps``: the currents of the coils, ``driven``: how far the equations of the coils on a voltage are off, of their terms."""
        eps, n = np.finfo(float).eps, len(self.kept)
        summed = [3*c*np.max(np.abs(v)) + np.max(np.abs(w)) for v, w in zip(a, e)]
        largest = max((np.max(np.abs(w[conducting]), initial=0.0) for w in e), default=0.0)
        field = 0.0
        nodes = eps*max(summed) > 1e-4*_FIELD_ROUNDING*largest
        coils = np.abs(self.coils) @ np.abs(amps).max(axis=0, initial=0.0)      # those between flux walls, which may cancel
        if n and largest and (nodes or np.any(coils)):
            lu, signs = spd_factor(splu, self.nodal), np.random.default_rng(0).choice([-1.0, 1.0], n)
            currents = [coils] if np.any(coils) else []
            if nodes:
                currents += [self.basis_size[:n] @ (self.magnitude @ (3*c*np.abs(v) + np.abs(w))) for v, w in zip(a, e)]
            for size in currents:                               # the potentials that currents of the size of the rounding drive
                field = max(field, eps*float(np.max(np.abs(self.gradient @ lu.solve(signs*size))))/largest)
        size = np.max(np.abs(voltage), initial=0.0)
        linked = eps*c*max(np.max(np.abs(v)) for v in a)*np.max(np.abs(self.loads).sum(axis=0), initial=0.0)
        told = []
        if field > _FIELD_ROUNDING:
            told.append(f"the electric field in the conductors (rounding {field:.1g} of the largest)")
        if size and linked > _VOLTAGE_ROUNDING*size:
            told.append(f"the voltages of the coils (rounding {linked/size:.1g} of the largest)")
        if driven > _VOLTAGE_ROUNDING:
            told.append(f"the currents of the coils on a voltage (their equations are off by {driven:.1g} of their terms)")
        if told:
            warnings.warn(
                f"{' and '.join(told)} cannot be computed to more digits: what they are left from is far larger, as in a conductor "
                "whose current has no way back, beside coils that lead each other's current back, or beside a conductor that a large voltage drives. The Joule power and the currents that they "
                "decide can be as wrong", ConductorPotentialWarning, stacklevel=level)

    def clean(self, residual):
        """As ``Gradients.clean``, of the rows of the edges, the current-driven conductors and the voltage-driven coils."""
        n, inner = len(self.free), len(self.kept)
        ports = slice(n, n + len(self.driven))
        coils = ports.stop + np.array(self.rows, dtype=int)
        change, more = self._solved(np.concatenate([self.test @ residual[:n], residual[ports]]), residual[coils])
        out = residual.copy()
        out[:n] -= (self.block @ (self.gradient @ change[:inner]) + self.driving[:, self.driven] @ change[inner:]
                    - self.loads[self.free][:, self.across] @ more)
        out[ports] = 0.0
        out[coils] = 0.0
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


class Density:
    """The flux density of states whose potential is almost only a gradient in the conductors, as after long steps under a voltage.

    The gradient grows with time and has no curl, and its rounding hides the rest. The electric field ``e`` does not grow, and with
    the currents of the coils it is the source of the flux: ``K y = M e + b I_c``, without ``c``. ``y`` is solved for by conjugate
    gradients, from the potential without its gradients. ``solve`` applies the factor of the matrix of a step, which is close to
    ``K`` on all but the gradients where the steps are long."""

    def __init__(self, gradients, stiffness, mass, free, solve, tet_edges, curl):
        self.gradients, self.mass, self.free, self.solve, self.tet_edges, self.curl = gradients, mass, free, solve, tet_edges, curl
        self.rows = stiffness[free].tocsr()
        self.block = self.rows[:, free]
        self.lu = spd_factor(splu, gradients.nodal) if len(gradients.kept) else None

    def _plain(self, x):
        """``x`` without its gradients in the conductors."""
        g = self.gradients
        for _ in range(2 if self.lu else 0):
            x = x - g.gradient @ self.lu.solve(g.test @ (g.block @ x))
        return x

    def _consistent(self, load):
        """``load`` without what the gradients see of it, which no ``K y`` has."""
        g = self.gradients
        return load - g.block @ (g.gradient @ self.lu.solve(g.test @ load)) if self.lu else load

    def _change(self, left):
        """``y`` of ``K y = left``, to a few digits."""
        left = self._consistent(left)
        if not np.any(left):
            return np.zeros(len(left))
        inverse = LinearOperator(self.block.shape, lambda r: self._plain(self.solve(self._consistent(np.ravel(r)))), dtype=float)
        return self._plain(cg(self.block, left, rtol=1e-6, atol=0.0, maxiter=30, M=inverse)[0])

    def flux(self, y):
        return np.einsum("te,ted->td", y[self.tet_edges], self.curl)

    def _size(self, change):
        whole = np.zeros(self.rows.shape[1])
        whole[self.free] = change
        return float(np.max(np.abs(self.flux(whole))))

    def __call__(self, a, e, load, terms):
        """``(B, what rounding may have changed of it)``; ``load``: the coils' ``b I_c``, ``terms``: the magnitudes of the terms
        ``e`` is summed from."""
        y, free = a.copy(), self.free
        y[free] = self._plain(a[free])
        source, change = (self.mass @ e + load)[free], np.inf
        for _ in range(5):
            step = self._change(source - self.rows @ y)
            size = self._size(step)
            if not size < 0.5*change:
                break
            y[free] += step
            change = size
        # what stays is the rounding of the product with K, seen in the last change, and that of the sources
        signs = np.random.default_rng(0).choice([-1.0, 1.0], len(free))
        noise = signs*np.finfo(float).eps*(abs(self.mass) @ terms + np.abs(load))[free]
        return self.flux(y), change + self._size(self._change(noise))


def flux_density(a, e, summed, c, load, tet_edges, curl, again):
    """``(B, lost)`` of the states ``a``: their curls, but where the rounding of the potential reaches these what ``again()``, a
    ``Density``, makes of the sources (as they are where it is None); ``lost``: the largest part of the largest that may be rounding.
    ``summed``: the terms the potential is summed from, ``c``: the largest coefficient of a step, ``load(k)``: the coils' ``b I_c``."""
    flux = np.einsum("ste,ted->std", a[:, tet_edges], curl)
    eps, size, solver = np.finfo(float).eps, np.array([np.max(np.abs(v)) for v in a]), None
    whole = eps*np.max(np.einsum("te,ted->td", summed[tet_edges], np.abs(curl)), initial=0.0)
    lost = whole*size/max(np.max(size, initial=0.0), np.finfo(float).tiny)
    done = np.zeros(len(a), dtype=bool)
    while again is not None:
        due = np.flatnonzero(~done & (lost > _AGAIN*np.max(np.abs(flux), initial=0.0)))
        if not len(due):
            break
        solver = solver or again()
        for k in due:
            better, left = solver(a[k], e[k], load(k), 3*c*np.abs(a[k]) + np.abs(e[k]))
            if left < lost[k]:
                flux[k], lost[k] = better, left
            done[k] = True
    largest = np.max(np.abs(flux), initial=0.0)
    return flux, float(np.max(lost, initial=0.0)/largest) if largest else (np.inf if np.any(lost) else 0.0)


def warn_rounding(potential, summed, rounding, level):
    """Say when the rounding of the terms that the ``potential`` is ``summed`` from reaches it, or that of the flux density, the part
    ``rounding`` of the largest, is not small."""
    largest, lost = np.max(np.abs(potential), initial=0.0), np.finfo(float).eps*np.max(summed, initial=0.0)
    if lost > SUM_ROUNDING*largest:
        warnings.warn(
            f"the fields of the branches nearly cancel, as those of coils that lead each other's current back beside a poor conductor: "
            f"their rounding is {lost/largest if largest else np.inf:.1g} of the vector potential, and the potential, the electric "
            "field, the voltages and the Joule power can be wrong by up to a thousand times that. Give coils in series as one coil "
            "with the sum of their current densities", ConductorPotentialWarning, stacklevel=level)
    if rounding > FLUX_ROUNDING:
        warnings.warn(
            f"the vector potential is almost only a gradient in the conductors, as after long steps under a voltage, and its rounding is "
            f"{rounding:.1g} of the largest flux density: the flux density and the magnetic energy "
            "can be wrong by up to a thousand times that. Take shorter steps, or conductors of one conductivity",
            ConductorPotentialWarning, stacklevel=level)
