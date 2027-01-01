# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the 2D and 3D electroquasistatic solvers share: inputs, the contrast-safe linear system, the solves.

Package-private: galerkin.electroquasistatic and galerkin.electroquasistatic3d hold the public functions,
and docs/packages/galerkin/electroquasistatic.md the contract. Everything here works on ``Cells``, P1
simplices with a weight per cell, so planar, axisymmetric and 3D problems take the same path.

**Why the unknowns are not the nodal potentials.** Next to a metal the row of a surface node holds the metal's
entries, 1e16 times those of a dielectric at 50 Hz. The dielectric part is rounded away in the assembled
matrix, and with it the net current balance of a conductor that no electrode holds: the solution can be wrong
by tens of percent while every residual of that matrix is at rounding level. ``ClusterSystem`` avoids the loss:

- below the largest coefficient, thresholds are set every factor ``LEVEL``; at each one, the connected groups
  of cells above it form clusters, which nest;
- a cluster has the potential of one of its members (its reference) as an unknown, and the other members carry
  their difference from it. A cluster that touches an electrode takes an electrode node as reference;
- a cell whose nodes all lie in a cluster has no entry in the cluster's column. This is decided from the
  connectivity, not left to cancel, so the cluster's row is its net current through the weaker cells around it;
- fields, and through them currents and charges, are computed from these unknowns.

The system is scaled by powers of two, solved directly and refined. The accepted solution satisfies
``|r_i| <= RESIDUAL_LIMIT (|K| |u| + |f|)_i`` in every row, a floating conductor's net current included.
"""
import warnings
from collections.abc import Mapping
from typing import NamedTuple

import numpy as np
import scipy.sparse as sp
from scipy.constants import epsilon_0
from scipy.sparse.csgraph import connected_components

from . import _electrostatics_common as common
from .core.checks import contains_live, finite_scalar, real_array
from .core.solve import spd_splu

LEVEL = 1e3
REFINEMENTS = 2
RESIDUAL_LIMIT = 1e-10
SCHEMES = ("sdirk2", "backward_euler")
GAMMA = 1.0 - 1.0 / np.sqrt(2.0)
#: the step, in relaxation times, at which SDIRK2 reverses a charge most: 1/(GAMMA (1 - 2 GAMMA)) = 8.24
LEAST_RATIO = 1.0 / (GAMMA * (1.0 - 2.0 * GAMMA))
#: a warning is given when SDIRK2 may reverse a charge by more than this fraction in one step
REVERSAL = 0.01


# A step reuses the held factorization of step size k when |dt - k| <= STEP_GROUPING k + TIME_ROUNDING eps
# max(|t_0|, |t_end|), with t_end the end of that step, and only while this tolerance is at most GROUPING_CAP k:
# the rule and the constants of the transient heat solver (galerkin._thermal3d). The last time of the whole grid
# must not enter: late instants would then make different early steps count as equal.
STEP_GROUPING = 1e-12
TIME_ROUNDING = 8
GROUPING_CAP = 1e-8


class Cells(NamedTuple):
    """P1 simplices: node ids (T, m), gradients (T, m, d), integration weights (T,), node count, and the
    component label of each node. The weight is the volume, times 2 pi r at the centroid in a revolution."""
    nodes: np.ndarray
    gradients: np.ndarray
    weights: np.ndarray
    size: int
    labels: np.ndarray


def cells(nodes, gradients, weights, size):
    if not np.all(np.isfinite(gradients)) or not np.all(np.isfinite(weights)) or np.any(weights <= 0):
        raise ValueError("electroquasistatic solve requires cells with positive finite measure")
    first = np.repeat(nodes[:, 0], nodes.shape[1] - 1)
    graph = sp.coo_array((np.ones(len(first)), (first, nodes[:, 1:].reshape(-1))), shape=(size, size))
    return Cells(nodes, gradients, weights, size, connected_components(graph, directed=False)[1])


# -- inputs ------------------------------------------------------------------------------------------------------

def refuse_live(name, value):
    held = list(value.values()) if isinstance(value, Mapping) else value
    if contains_live(held):
        raise TypeError(f"{name}: this solver runs on NumPy and carries no derivative; pass NumPy numbers")


def per_cell(mesh, count, value, label, scalar):
    """(T,) values from a scalar, a (T,) array or a {region name: scalar} table; ``scalar`` checks each."""
    refuse_live(label, value)
    if isinstance(value, Mapping):
        if mesh.regions is None or mesh.region_names is None:
            raise ValueError(f"{label} per region needs mesh.regions and mesh.region_names")
        names = list(mesh.region_names)
        unknown = [k for k in value if k not in names]
        missing = [n for n in names if n not in value]
        if unknown or missing:
            raise ValueError(f"{label} regions must match mesh.region_names exactly; "
                             f"missing {missing}, unknown {unknown}")
        return np.asarray([scalar(value[n], f"{label} in region {n!r}") for n in names])[mesh.regions]
    a = np.asarray(value)
    if a.ndim == 0:
        return np.full(count, scalar(value, label))
    if a.shape != (count,):
        raise ValueError(f"{label} must be a scalar, a region table or one value per cell, shape ({count},); "
                         f"got shape {a.shape}")
    return np.asarray([scalar(v, label) for v in a.tolist()])


def conductivity(mesh, count, value):
    def scalar(v, label):
        v = finite_scalar(v, label)
        if v < 0:
            raise ValueError(f"{label} must be a finite real scalar >= 0 in S/m")
        return v
    return per_cell(mesh, count, value, "electrical_conductivity", scalar)


def permittivity(mesh, count, value, *, real):
    """(T,) relative permittivity in exp(-i omega t): Re > 0, Im >= 0 (``real``: no imaginary part)."""
    def scalar(v, label):
        a = np.asarray(v)
        if isinstance(v, (bool, np.bool_)) or a.shape != () or a.dtype.kind not in "iufc" or not np.isfinite(a):
            raise ValueError(f"{label} must be a finite scalar with Re > 0 and Im >= 0")
        if real and a.dtype.kind == "c":
            raise ValueError(f"{label} must be real in the time domain: a loss tangent belongs to one frequency; "
                             "give the loss as electrical_conductivity")
        if not a.real > 0 or a.imag < 0:
            raise ValueError(f"{label} must have Re > 0 and Im >= 0 (exp(-i omega t): eps' (1 + i tan d) is a loss)")
        return a.item()
    return per_cell(mesh, count, value, "relative_permittivity", scalar)


def charge_density(mesh, count, value):
    if value is None:
        return np.zeros(count)
    return per_cell(mesh, count, value, "initial_free_charge_density", finite_scalar)


class Electrodes(NamedTuple):
    """``sets`` {name: sorted node ids}, ``nodes`` every electrode node, ``values(t)`` their potentials."""
    sets: dict
    nodes: np.ndarray
    values: object


def electrodes(conductors, ground, mesh_cells, *, kind):
    """``kind``: "real" (scalar or per node), "complex" (the same, complex allowed), "time" (or a callable)."""
    n = mesh_cells.size
    if not isinstance(conductors, Mapping) or not conductors or not all(isinstance(k, str) for k in conductors):
        raise ValueError("conductors must map at least one name to a (node ids, volts) pair")
    sets, sources = {}, []

    def add(name, ids, volts):
        listed = np.asarray(ids).reshape(-1)
        nodes = common.node_set(ids, n, f"conductor {name!r}")
        order = None if len(listed) != len(nodes) else np.argsort(listed)
        sets[name] = nodes
        sources.append((name, volts, len(nodes), order))

    for name, item in conductors.items():
        try:
            ids, volts = item
        except (TypeError, ValueError):
            raise ValueError(f"conductor {name!r} must be a (node ids, volts) pair") from None
        refuse_live(f"conductor {name!r} potential", volts)
        add(name, ids, volts)
    if ground is not None:
        if "ground" in sets:
            raise ValueError("a conductor named 'ground' and the ground argument cannot both be given")
        add("ground", ground, 0.0)
    nodes = np.concatenate(list(sets.values()))
    if len(np.unique(nodes)) != len(nodes):
        raise ValueError("two conductors (or a conductor and the ground) share mesh nodes; conductors must not touch")
    missing = np.setdiff1d(mesh_cells.labels, mesh_cells.labels[nodes])
    if len(missing):
        raise ValueError(f"mesh component {int(missing[0])} touches no conductor: its potential is undetermined")

    def numbers(value, name, count, order):
        label = f"conductor {name!r} potential"
        if kind == "complex" and np.asarray(value).dtype.kind == "c":
            a = np.array(value, dtype=complex)
            if not np.all(np.isfinite(a)):
                raise ValueError(f"{label} must be finite")
        else:
            a = real_array(value, label)
        if a.shape == ():
            return np.full(count, a[()])
        if order is None or a.shape != (count,):
            raise ValueError(f"{label} must be scalar volts or one value per listed node, shape ({count},)")
        return a[order]

    def values(time=None):
        parts = []
        for name, volts, count, order in sources:
            if callable(volts):
                if kind != "time":
                    raise ValueError(f"conductor {name!r} potential: a function of time needs the transient solve")
                volts = volts(time)
                refuse_live(f"conductor {name!r} potential", volts)
            parts.append(numbers(volts, name, count, order))
        return np.concatenate(parts)
    return Electrodes(sets, nodes, values)


# -- the linear system -------------------------------------------------------------------------------------------

class ClusterSystem:
    """``D^T W D V = f`` on the free nodes with ``V`` given at ``fixed`` nodes; ``W`` the cell coefficients.

    ``coefficient`` (T,) is real positive, or complex with real and imaginary parts of one sign each (a passive
    material at one frequency). ``solve(load, values)`` returns the unknowns; ``potential`` and ``field`` turn
    them into nodal volts and cell gradients, ``restrict_flux`` applies ``D^T`` to cell vectors in this basis.
    """

    def __init__(self, mesh_cells, coefficient, fixed):
        self.cells = mesh_cells
        if not np.all(np.isfinite(coefficient)) or np.any(coefficient == 0):
            raise ValueError("material coefficients exceed the floating-point range")
        self._build_unknowns(np.abs(coefficient), fixed)
        weight = np.repeat(coefficient * mesh_cells.weights, mesh_cells.gradients.shape[2])
        K = (self.gradient.T @ (sp.diags_array(weight) @ self.gradient)).tocsr()
        if not np.all(np.isfinite(K.data)):
            raise ValueError("assembled electroquasistatic matrix exceeds floating-point range")
        self.known = np.isin(self.reference, fixed)
        self.free = np.flatnonzero(~self.known)
        self.rows = K[self.free]
        diagonal = np.abs(K.diagonal()[self.free])
        if np.any(diagonal < np.finfo(float).tiny):
            raise ValueError("assembled electroquasistatic matrix is below the floating-point range")
        self.scale = np.exp2(-np.round(np.log2(diagonal) / 2.0))
        S = sp.diags_array(self.scale)
        self.matrix = (S @ self.rows[:, self.free] @ S).tocsc()
        self.factor = None
        if len(self.free):
            try:
                self.factor = factorize(self.matrix)
            except RuntimeError as exc:
                raise ValueError("singular electroquasistatic system") from exc

    def _build_unknowns(self, size, fixed):
        nodes, n = self.cells.nodes, self.cells.size
        is_fixed = np.zeros(n, dtype=bool)
        is_fixed[fixed] = True
        reference = np.arange(n)              # the member whose potential an unknown stands for
        parent = np.full(n, -1)
        dropped = np.zeros(n, dtype=bool)     # an unknown that is its own cluster's reference: always zero
        top = np.arange(n)                    # the outermost unknown each node belongs to so far
        ancestors = [np.arange(n)]            # per level, the unknown of each node (-1: none)
        threshold, smallest, used = size.max() / LEVEL, size.min(), 0
        while threshold > smallest:
            strong = nodes[size >= threshold]
            threshold /= LEVEL
            if len(strong) == used:
                continue
            used = len(strong)
            first = np.repeat(strong[:, 0], strong.shape[1] - 1)
            graph = sp.coo_array((np.ones(len(first)), (first, strong[:, 1:].reshape(-1))), shape=(n, n))
            labels = connected_components(graph, directed=False)[1]
            members = np.unique(strong)
            children, position = np.unique(top[members], return_index=True)
            group = labels[members[position]]
            order = np.lexsort((children, ~is_fixed[reference[children]], group))
            children, group = children[order], group[order]
            start = np.flatnonzero(np.r_[True, group[1:] != group[:-1]])
            count = np.diff(np.r_[start, len(group)])
            merged = count > 1
            if not np.any(merged):
                continue
            new = np.full(len(start), -1)
            new[merged] = len(reference) + np.arange(np.count_nonzero(merged))
            of_label = np.full(n, -1)
            of_label[group[start]] = new
            reference = np.r_[reference, reference[children[start[merged]]]]
            parent = np.r_[parent, np.full(np.count_nonzero(merged), -1)]
            dropped = np.r_[dropped, np.zeros(np.count_nonzero(merged), dtype=bool)]
            dropped[children[start[merged]]] = True
            owner = np.repeat(new, count)
            parent[children[owner >= 0]] = owner[owner >= 0]
            level = np.full(n, -1)
            level[members] = of_label[labels[members]]
            top = np.where(level >= 0, level, top)
            ancestors.append(level)
        number = np.cumsum(~dropped) - 1
        number[dropped] = -1
        self.reference = reference[~dropped]
        above = parent[~dropped]
        self.parent_reference = np.where(above >= 0, reference[above], -1)
        gradients = self.cells.gradients
        T, m, d = gradients.shape
        size_u = len(self.reference)
        spread_rows, spread_cols, rows, cols, data = [], [], [], [], []
        for depth, level in enumerate(ancestors):
            unknown = np.where(level >= 0, number[level], -1)
            held = np.flatnonzero(unknown >= 0)
            spread_rows.append(held)
            spread_cols.append(unknown[held])
            local = unknown[nodes]
            keep = local >= 0
            if depth:                         # a cell inside the cluster has no part in its column
                keep &= ~np.all(level[nodes] == level[nodes[:, :1]], axis=1)[:, None]
            t, a = np.nonzero(keep)
            rows.append((t[:, None] * d + np.arange(d)).reshape(-1))
            cols.append(np.repeat(local[t, a], d))
            data.append(gradients[t, a].reshape(-1))
        spread_rows, spread_cols = np.concatenate(spread_rows), np.concatenate(spread_cols)
        self.spread = sp.csr_array((np.ones(len(spread_rows)), (spread_rows, spread_cols)), shape=(n, size_u))
        self.gradient = sp.csr_array((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                                     shape=(T * d, size_u))
        self.gradient.sum_duplicates()

    def boundary(self, fixed, values):
        """The known unknowns for the potentials ``values`` at the nodes ``fixed``, zero elsewhere."""
        nodal = np.zeros(self.cells.size, dtype=values.dtype)
        nodal[fixed] = values
        inner = self.parent_reference >= 0
        u = nodal[self.reference]
        u[inner] -= nodal[self.parent_reference[inner]]
        u[~self.known] = 0.0
        return u

    def restrict(self, nodal):
        return self.spread.T @ nodal

    def restrict_flux(self, vectors):
        """``D^T`` of (T, d) cell vectors already multiplied by the cell weights."""
        return self.gradient.T @ vectors.reshape(-1)

    def potential(self, u):
        return self.spread @ u

    def field(self, u):
        """grad V per cell, (T, d)."""
        return (self.gradient @ u).reshape(len(self.cells.nodes), -1)

    def solve(self, load, known):
        """The unknowns for a ``load`` in this basis and the ``known`` unknowns of ``boundary``."""
        u = known.astype(np.result_type(self.matrix.dtype, load.dtype, known.dtype))
        if not len(self.free):
            return u
        b = self.scale * (load[self.free] - self.rows @ u)
        x = self._apply(b)
        for _ in range(REFINEMENTS):
            x = x + self._apply(b - self.matrix @ x)
        u[self.free] = self.scale * x
        residual = np.abs(self.rows @ u - load[self.free])
        terms = np.abs(self.rows) @ np.abs(u) + np.abs(load[self.free])
        if not np.all(np.isfinite(u)) or not np.all(residual <= RESIDUAL_LIMIT * terms):
            raise ValueError("electroquasistatic solve failed the row-wise residual tolerance")
        return u

    def _apply(self, b):
        if self.matrix.dtype.kind != "c" and b.dtype.kind == "c":
            return self.factor.solve(b.real) + 1j * self.factor.solve(b.imag)
        return self.factor.solve(b.astype(self.matrix.dtype, copy=False))


def factorize(matrix):
    """SuperLU in symmetric mode without pivoting: the matrix is positive definite, or complex symmetric with
    real and (up to sign) imaginary parts positive semidefinite, for which elimination is stable unpivoted."""
    return spd_splu(matrix)


def nodal_flux(mesh_cells, vectors):
    """``int j . grad phi_i`` per node of a constant (T, d) cell vector ``j``."""
    local = np.einsum("tad,td->ta", mesh_cells.gradients, mesh_cells.weights[:, None] * vectors)
    flat = mesh_cells.nodes.reshape(-1)
    if local.dtype.kind == "c":
        return (np.bincount(flat, local.real.reshape(-1), mesh_cells.size)
                + 1j * np.bincount(flat, local.imag.reshape(-1), mesh_cells.size))
    return np.bincount(flat, local.reshape(-1), mesh_cells.size)


def _finite(*values):
    if not all(np.all(np.isfinite(v)) for v in values):
        raise ValueError("electroquasistatic fields, charges or powers exceed floating-point range")


# -- one frequency -----------------------------------------------------------------------------------------------

def angular_frequency(value):
    value = finite_scalar(value, "frequency")
    if value <= 0:
        raise ValueError("frequency must be > 0 Hz; at zero frequency use the steady conduction solvers")
    return 2.0 * np.pi * value


def harmonic(mesh_cells, omega, eps_r, sigma, terminals, right_sides):
    """[(V, E, J, terminal currents, loss)] for each vector of electrode potentials, exp(-i omega t)."""
    lossy = sigma + omega * epsilon_0 * np.imag(eps_r)
    kappa = lossy - 1j * omega * epsilon_0 * np.real(eps_r)
    system = ClusterSystem(mesh_cells, kappa, terminals.nodes)
    out = []
    for values in right_sides:
        u = system.solve(np.zeros(len(system.reference), dtype=complex), system.boundary(terminals.nodes, values))
        gradient = system.field(u)
        nodal = nodal_flux(mesh_cells, kappa[:, None] * gradient)
        current = {name: complex(np.sum(nodal[nodes])) for name, nodes in terminals.sets.items()}
        loss = 0.5 * float(np.sum(mesh_cells.weights * lossy * np.sum(np.abs(gradient) ** 2, axis=1)))
        V, E, J = system.potential(u), -gradient, -kappa[:, None] * gradient
        _finite(V, E, J, loss, list(current.values()))
        out.append((V, E, J, current, loss))
    return out


# -- time --------------------------------------------------------------------------------------------------------

def times(value):
    t = real_array(value, "time")
    if t.ndim != 1 or len(t) < 2 or np.any(np.diff(t) <= 0):
        raise ValueError("time must be a strictly increasing 1D array of at least two instants (s)")
    return t


def sdirk2_factor(ratio):
    """What one SDIRK2 step leaves of a charge that relaxes with time constant tau, at ``ratio = dt/tau``: zero at
    2.41, -0.207 (its least value) at 8.24, and towards zero from below as the step grows."""
    ratio = np.asarray(ratio, dtype=float)
    damping = 1.0 + GAMMA * ratio                 # divided twice, so that a metal's ratio near 1e19 does not overflow
    return (1.0 - (1.0 - 2.0 * GAMMA) * ratio) / damping / damping


def _warn_reversal(steps, eps, sigma):
    # The factor falls up to 8.24 relaxation times and rises after, so per material one of two steps is the worst.
    steps, rate = np.unique(steps), np.unique(sigma / eps)
    rate = rate[rate > 0]
    if not len(rate):
        return
    above = np.minimum(np.searchsorted(steps, LEAST_RATIO / rate), len(steps) - 1)
    ratio = np.concatenate([steps[above] * rate, steps[np.maximum(above - 1, 0)] * rate])
    rate = np.concatenate([rate, rate])
    factor = sdirk2_factor(ratio)
    k = int(np.argmin(factor))
    if factor[k] < -REVERSAL:
        warnings.warn(f"a time step of {ratio[k] / rate[k]:.3g} s is {ratio[k]:.3g} relaxation times eps/sigma "
                      f"({1.0 / rate[k]:.3g} s) of a material: time_integration='sdirk2' can reverse the sign of a "
                      f"relaxing charge there (factor {factor[k]:.2f} per step); take steps below 2.4 relaxation "
                      "times, or 'backward_euler', which never reverses it", RuntimeWarning, stacklevel=4)


def same_step(step, held, origin, end):
    """Whether ``step``, which ends at ``end`` on a grid from ``origin``, may use the matrix built for ``held``."""
    tolerance = STEP_GROUPING * held + TIME_ROUNDING * np.finfo(float).eps * max(abs(origin), abs(end))
    return step == held or (tolerance <= GROUPING_CAP * held and abs(step - held) <= tolerance)


def transient(mesh_cells, time, eps_r, sigma, terminals, initial_potential, initial_load, scheme, on_step=None):
    """Histories of V, E, the nodal free charge, the terminals' delivered charge and conduction current, the loss
    power and the stored energy. The unknown of the scheme is the nodal charge ``q = D^T W_eps D V``, which obeys
    ``dq/dt = -D^T W_sigma D V`` at every node that no electrode holds.

    ``on_step(k, step, density)``, if given, is called after the instant ``k`` with what passed in each cell since the one before,
    conduction and displacement together, which adds up to nothing at every such node: the mean current density (T, d) A/m^2 over
    the ``step`` in s, and at the first instant, whose ``step`` is None, the charge per area, C/m^2."""
    if scheme not in SCHEMES:
        raise ValueError(f"time_integration must be one of {SCHEMES}, not {scheme!r}")
    if on_step is not None and not callable(on_step):
        raise TypeError("on_step: None or a function of (instant, step, density)")
    eps, fixed = epsilon_0 * eps_r, terminals.nodes
    if scheme == "sdirk2":
        _warn_reversal(np.diff(time), eps, sigma)
    weights = mesh_cells.weights
    if initial_potential is None:
        before = np.zeros(mesh_cells.size)
    else:
        refuse_live("initial_electric_potential", initial_potential)
        before = real_array(initial_potential, "initial_electric_potential")
        if before.shape != (mesh_cells.size,):
            raise ValueError(f"initial_electric_potential must have shape ({mesh_cells.size},)")
    start = np.einsum("tad,ta->td", mesh_cells.gradients, before[mesh_cells.nodes] - before[mesh_cells.nodes[:, :1]])
    q = nodal_flux(mesh_cells, eps[:, None] * start) + initial_load
    held = q.copy()                                   # the charge each electrode node had before the first instant
    passed = np.zeros(mesh_cells.size)                # int (conduction current out of each node) dt
    S, d = len(time), mesh_cells.gradients.shape[2]
    V, E = np.empty((S, mesh_cells.size)), np.empty((S, len(weights), d))
    free_charge = np.empty((S, mesh_cells.size))
    charge = {name: np.empty(S) for name in terminals.sets}
    current = {name: np.empty(S) for name in terminals.sets}
    power, energy = np.empty(S), np.empty(S)

    def store(k, system, u, gradient):
        displaced = nodal_flux(mesh_cells, eps[:, None] * gradient)
        conducted = nodal_flux(mesh_cells, sigma[:, None] * gradient)
        V[k], E[k], free_charge[k] = system.potential(u), -gradient, displaced
        free_charge[k, fixed] = 0.0
        for name, nodes in terminals.sets.items():
            charge[name][k] = np.sum(displaced[nodes] - held[nodes] + passed[nodes])
            current[name][k] = np.sum(conducted[nodes])
        square = weights * np.sum(gradient ** 2, axis=1)
        power[k], energy[k] = np.sum(sigma * square), 0.5 * np.sum(eps * square)

    # The jump at the first instant: free charge stays where it is, only the polarization follows.
    system = ClusterSystem(mesh_cells, eps, fixed)
    u = system.solve(system.restrict(q), system.boundary(fixed, terminals.values(float(time[0]))))
    gradient = system.field(u)
    store(0, system, u, gradient)
    if on_step is not None:
        on_step(0, None, -eps[:, None] * (gradient - start))

    implicit = GAMMA if scheme == "sdirk2" else 1.0
    dt, system = 0.0, None

    def stage(instant, earlier):
        """Solve ``(eps + implicit dt sigma)`` at ``instant``; ``earlier`` is dt W_sigma grad V of prior stages."""
        load = system.restrict(q)
        if earlier is not None:
            load = load - system.restrict_flux(weights[:, None] * earlier)
        u = system.solve(load, system.boundary(fixed, terminals.values(instant)))
        return u, system.field(u)

    for k in range(1, S):
        begin, step = float(time[k - 1]), float(time[k] - time[k - 1])
        if system is None or not same_step(step, dt, float(time[0]), float(time[k])):
            dt = step
            system = ClusterSystem(mesh_cells, eps + implicit * dt * sigma, fixed)
        earlier = None
        if scheme == "sdirk2":
            _, gradient = stage(begin + GAMMA * dt, None)
            earlier = ((1.0 - GAMMA) * dt * sigma)[:, None] * gradient
        u, gradient = stage(float(time[k]), earlier)
        conducted = (implicit * dt * sigma)[:, None] * gradient
        conducted = conducted if earlier is None else conducted + earlier
        moved = nodal_flux(mesh_cells, conducted)
        q = q - moved
        passed = passed + moved
        store(k, system, u, gradient)
        if on_step is not None:
            on_step(k, dt, -(conducted + eps[:, None] * (gradient + E[k - 1])) / dt)
    _finite(V, E, free_charge, power, energy, *charge.values(), *current.values())
    return V, E, free_charge, charge, current, power, energy
