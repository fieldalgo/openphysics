# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Solid-liquid phase change in 3D by the enthalpy method on a fixed SI P1 tetrahedron mesh.

Explicit submodule only. See docs/packages/galerkin/phase_change3d.md.

The 3D counterpart of ``galerkin.phase_change.solve_phase_change_heat_regions``. One unknown per node, the lumped
mixture enthalpy Hbar_i = sum_r w_i^r H_r(T_i) / w_i with w_i^r = sum of V/4 over the node's region-r tetrahedra;
one temperature per node, the inverse of that monotone graph. Each backward-Euler step solves

    W (H - H_old)/dt + sum_r C_r(u_r(T)) + Hc T - B + G + Rad(T) - F = 0

with C_r the edge form of region r's k = 1 P1 tetrahedron stiffness, Hc and B the exact convection face mass
h A/12 (1 + delta_ij) and its ambient load, G the outward flux load, Rad(T) the outward radiation
eps sigma (T^4 - T_amb^4) on Radon's 7-point rule of the P1 face temperature, and F = sum_r Q_r w^r. The Newton
iteration, its side rule, line search, relaxation, stopping test, cap and step heat balance are those of the 2D region
solve (``galerkin._phase_change_regions.advance``, shared code), with the radiation tangent, a radiation
admissibility (T > 0 K) and the radiation summands in the balance's rounding level added. Above
``_spd_solve.ITERATIVE_ABOVE`` free nodes each Newton direction is solved iteratively after eliminating the plateau
nodes (conjugate gradients where the reduced matrix is symmetric, right-preconditioned GMRES(50) otherwise).
"""
from collections.abc import Mapping
from dataclasses import dataclass, fields
from numbers import Integral
from types import MappingProxyType, SimpleNamespace
import time as _time
import warnings

import numpy as np
from scipy.sparse import coo_array, diags_array
from scipy.sparse.linalg import LinearOperator, gmres
from .core.solve import splu

from . import _spd_solve
from . import phase_change as _phase_change
from ._phase_change_regions import RegionLaw, advance, balance_kept, check_region_start, dirichlet_map
from ._phase_change_regions import frozen_material, sample_dirichlet
from ._public import ResultSurface, refuse_text
from ._radiation3d import surface_radiation_3d
from ._thermal3d import boundary_system, natural_faces
from .core.solve import factored
from .core.tets import refuse_subnormal_volumes
from .core.tets import tet_gradients as _tet_gradients
from .mesh3d import Mesh3D

__all__ = ["PhaseChange3DBoundWarning", "PhaseChange3DConvergenceError", "PhaseChange3DResult",
           "solve_phase_change_heat_3d"]

#: the Newton limits of the 2D engine, read at call time (galerkin.phase_change): iterations
#: MAX_ITERATIONS + ITERATIONS_PER_NODE x (free nodes), MAX_HALVINGS line-search halvings, RELAXATION_STEPS relaxation
#: steps when no descent is found, BALANCE_TOLERANCE of the step heat balance
MAX_ITERATIONS = _phase_change.MAX_ITERATIONS
ITERATIONS_PER_NODE = _phase_change.ITERATIONS_PER_NODE
MAX_HALVINGS = _phase_change.MAX_HALVINGS
RELAXATION_STEPS = _phase_change.RELAXATION_STEPS
BALANCE_TOLERANCE = _phase_change.BALANCE_TOLERANCE
#: the iterative path's correction limit: a solve is accepted when its last correction changes no value by more than
#: this share of the largest (``_spd_solve``'s rule, the limit of the steady 3D heat solve)
CORRECTION_LIMIT = 1e-10
#: GMRES restart length
GMRES_RESTART = 50
#: an iteration that is not accepted falls back to the direct solve of the free block up to this many free nodes;
#: above, its last iterate is used as an inexact direction (the 2.7 GB factor measured at 89,417 unknowns bounds it)
DIRECT_FALLBACK_NODES = 100_000
#: tetrahedra per assembly chunk (bounds the COO temporaries)
_CHUNK = 200_000
#: the lumped P1 weight of a tetrahedron's vertex, V/4 (named so that the tests can inject the 2D share V/3)
_LUMPED_SHARE = 0.25
#: whether the plateau rows of the iterative path take their coupling (K + C)_PN y_N (named for the tests'
#: injection; always True in use)
_COUPLE_PLATEAU = True
PRECONDITIONERS = ("diagonal", "amg")


class PhaseChange3DBoundWarning(UserWarning):
    """A solve's nodal temperature left the range of its start, prescribed and ambient temperatures (a side is
    checked only without heat added or removed on that side); one warning per side exceeded. The text names the
    possible causes in this run: obtuse dihedral angles, convection with h dx/k > 1 (the consistent face mass, k of the
    region behind the face) or lumped_mass=False. The result is unchanged; ``temperature_bounds`` holds the bounds,
    the checked sides and the extremes."""


class PhaseChange3DConvergenceError(ValueError):
    """A backward-Euler step whose Newton iteration did not converge; no partial result.

    ``time_index`` is the index of the step's end time in the requested times, ``time`` that time in s,
    ``history`` the normalized free residuals of the iterations and ``reason`` why it stopped.
    """

    def __init__(self, time_index, *, time, history, reason):
        refuse_text("time", time)
        self.time_index = int(time_index)
        self.time = float(time)
        self.history = tuple(float(r) for r in history)
        self.reason = str(reason)
        super().__init__(f"3D phase change step to time index {self.time_index} (time={self.time!r}) did not "
                         f"converge: {self.reason}; normalized residuals {list(self.history)}")


_RATES = ("generated_heat_rate", "reaction_heat_rate", "residual_heat_rate", "heat_storage_rate",
          "outward_prescribed_heat_rate", "outward_convective_heat_rate", "outward_radiative_heat_rate")
_TOTALS = ("total_generated_heat_rate", "total_reaction_heat_rate", "total_heat_storage_rate",
           "total_outward_prescribed_heat_rate", "total_outward_convective_heat_rate",
           "total_outward_radiative_heat_rate")


@dataclass(frozen=True, eq=False)
class PhaseChange3DResult(ResultSurface):
    """A 3D phase-change history over material regions: rates in W, heat in J, volumes in m^3.

    time (Nt,) s. Nodal fields at the stored times ``stored_time_index`` (S,) (every time unless the solve was given
    ``stored_steps``): temperature, liquid_fraction and volumetric_enthalpy (S,N) in K, 1 and J/m^3 (the node's
    lumped mixture enthalpy; liquid_fraction at a node shared by regions is their latent-heat-weighted mean).
    Nodal step rates (S',N) W for the steps ending at the stored times after time[0], ``stored_step_index`` (S',)
    (step i ends at time[i]): generated, reaction (at fixed nodes, positive injects), residual, heat storage
    W (H_n - H_n-1)/dt, outward prescribed G, outward convective Hc T - B and outward radiative. Always kept, per step
    (Nt-1,): ``total_<rate>`` the sums of those rates over the nodes (generated, reaction, heat_storage,
    outward_prescribed, outward_convective, outward_radiative), ``heat_rate_magnitude`` the sum of their absolute
    nodal values and ``heat_imbalance`` the step's imbalance as the solve judged it (storage - generated - reaction
    + outward rates); ``region_heat_storage_rate`` (Nt-1,R) each region's sum_i w_i^r (H_r,i - H_r,i^old)/dt;
    iteration_count, linear_iterations and inexact_directions (Nt-1,) and newton_residuals (one tuple per step).
    Per time (Nt,): stored_heat (J), and per region (Nt,R) in ``regions`` order latent_heat, sensible_heat (J) and
    melted_volume (m^3). ``heat_flux(time_index)`` computes the (T,3) W/m^2 flux, -grad of each tetrahedron's own
    region Kirchhoff interpolant, at a stored time. ``temperature_bounds`` (read-only mapping): lower, upper (K, the
    range of the start, prescribed and ambient temperatures), lower_checked, upper_checked (a side is checked only
    without heat added or removed on that side), minimum, maximum (K over every time) with minimum_at, maximum_at
    ((node, time index)) and causes (the known causes of an excursion that apply to the run); see
    PhaseChange3DBoundWarning.
    """
    time: np.ndarray
    stored_time_index: np.ndarray
    stored_step_index: np.ndarray
    temperature: np.ndarray
    liquid_fraction: np.ndarray
    volumetric_enthalpy: np.ndarray
    generated_heat_rate: np.ndarray
    reaction_heat_rate: np.ndarray
    residual_heat_rate: np.ndarray
    heat_storage_rate: np.ndarray
    outward_prescribed_heat_rate: np.ndarray
    outward_convective_heat_rate: np.ndarray
    outward_radiative_heat_rate: np.ndarray
    total_generated_heat_rate: np.ndarray
    total_reaction_heat_rate: np.ndarray
    total_heat_storage_rate: np.ndarray
    total_outward_prescribed_heat_rate: np.ndarray
    total_outward_convective_heat_rate: np.ndarray
    total_outward_radiative_heat_rate: np.ndarray
    heat_rate_magnitude: np.ndarray
    heat_imbalance: np.ndarray
    region_heat_storage_rate: np.ndarray
    stored_heat: np.ndarray
    latent_heat: np.ndarray
    sensible_heat: np.ndarray
    melted_volume: np.ndarray
    prescribed_node_ids: np.ndarray
    prescribed_temperature: np.ndarray
    node_coordinates: np.ndarray
    tets: np.ndarray
    regions: dict
    iteration_count: np.ndarray
    linear_iterations: np.ndarray
    inexact_directions: np.ndarray
    newton_residuals: tuple
    temperature_bounds: Mapping

    BASIS = "3d"
    UNITS = MappingProxyType({
        "time": "s", "temperature": "K", "liquid_fraction": "1", "volumetric_enthalpy": "J/m^3",
        **dict.fromkeys(_RATES, "W"), **dict.fromkeys(_TOTALS, "W"),
        "heat_rate_magnitude": "W", "heat_imbalance": "W", "region_heat_storage_rate": "W", "stored_heat": "J",
        "latent_heat": "J", "sensible_heat": "J", "melted_volume": "m^3", "prescribed_temperature": "K",
        "node_coordinates": "m", "iteration_count": "1", "linear_iterations": "1", "inexact_directions": "1"})

    def __post_init__(self):
        integer = {"prescribed_node_ids", "tets", "iteration_count", "linear_iterations", "inexact_directions",
                   "stored_time_index", "stored_step_index"}
        for f in fields(self):
            value = getattr(self, f.name)
            if isinstance(value, np.ndarray):
                copy = np.array(value, dtype="<i8" if f.name in integer else "<f8", copy=True)
                copy.flags.writeable = False
                object.__setattr__(self, f.name, copy)

    def heat_flux(self, time_index):
        """(T,3) W/m^2 at ``time[time_index]``, which must be a stored time: -grad of each tetrahedron's own region
        Kirchhoff interpolant u_r(T) (computed on request, not stored)."""
        if isinstance(time_index, bool) or not isinstance(time_index, (Integral, np.integer)):
            raise ValueError(f"heat_flux takes an integer time index, got {time_index!r}")
        index = int(time_index) + (len(self.time) if int(time_index) < 0 else 0)
        rows = np.flatnonzero(self.stored_time_index == index)
        if not len(rows):
            raise ValueError(f"time index {time_index!r} is not stored; stored: {self.stored_time_index.tolist()}")
        us = self._kirchhoff(self.temperature[rows[0]])
        flux = np.empty((len(self.tets), 3))
        for start in range(0, len(self.tets), _CHUNK):
            stop = min(start + _CHUNK, len(self.tets))
            t = self.tets[start:stop]
            grads, _ = _tet_gradients(SimpleNamespace(nodes=self.node_coordinates, tets=t, num_tets=len(t)))
            u = np.empty(t.shape)
            for r, ur in enumerate(us):
                sel = self._tet_regions[start:stop] == r
                u[sel] = ur[t[sel]]
            flux[start:stop] = -np.einsum("tnd,tn->td", grads, u)
        return flux


def _real(value, name):
    if isinstance(value, bool) or not isinstance(value, (Integral, float, np.floating, np.integer)):
        raise ValueError(f"{name} must be a finite real number, got {value!r}")
    value = float(value)
    if not np.isfinite(value):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return value


def _region_system(mesh, names, lumped):
    """Per-region k = 1 P1 tetrahedron stiffness in edge form, lumped weights (R, N) V/4 and (consistent mass only)
    per-region P1 masses V/20 (1 + delta_ij): the tuple ``_phase_change_regions.region_system`` gives in 2D."""
    n, tets, reg = mesh.num_nodes, mesh.tets, np.asarray(mesh.regions)
    volumes = mesh.volumes()
    consistent = (np.ones((4, 4)) + np.eye(4)) / 20.0
    edges, offsum, weights, masses, cells = [], [], [], [], []
    for r in range(len(names)):
        sel = reg == r
        cells.append(sel)
        index = np.flatnonzero(sel)
        K = coo_array((n, n)).tocsr()
        Mr = coo_array((n, n)).tocsr() if not lumped else None
        for start in range(0, len(index), _CHUNK):
            part = index[start:start + _CHUNK]
            t = tets[part]
            grads, vol = _tet_gradients(SimpleNamespace(nodes=mesh.nodes, tets=t, num_tets=len(t)))
            local = vol[:, None, None] * np.einsum("tad,tbd->tab", grads, grads)
            rows, cols = np.repeat(t, 4, axis=1).ravel(), np.tile(t, (1, 4)).ravel()
            K = K + coo_array((local.ravel(), (rows, cols)), shape=(n, n)).tocsr()
            if Mr is not None:
                Mr = Mr + coo_array(((volumes[part][:, None, None] * consistent).ravel(), (rows, cols)),
                                    shape=(n, n)).tocsr()
        K = K.tocoo()
        off = K.row != K.col
        er, ec, ew = K.row[off], K.col[off], K.data[off]
        s = np.bincount(er, weights=ew, minlength=n)
        offsum.append((coo_array((ew, (er, ec)), shape=(n, n)) + diags_array(-s)).tocsr())
        upper = er < ec
        edges.append((er[upper], ec[upper], ew[upper]))
        weights.append(np.bincount(tets[sel].ravel(), weights=np.repeat(volumes[sel] * _LUMPED_SHARE, 4),
                                   minlength=n))
        if Mr is not None:
            masses.append(Mr)
    return edges, offsum, np.array(weights), masses, cells


class _Radiation:
    """The radiating faces as ``_phase_change_regions.advance`` takes them (``SurfaceRadiation3D`` underneath)."""

    def __init__(self, surface):
        self.surface = surface
        self.nodes = surface.nodes
        self.levels = sorted({float(v) for v in surface.ambient[:, 0]})
        self.outward, self.magnitude, self.tangent = surface.outward, surface.magnitude, surface.tangent
        self.drive = surface.net_magnitude
        self.summands = surface.magnitude            # the balance's rounding level: eps sigma (T^4 + T_amb^4) A

    def bound_matrix(self, temperature):
        return self.surface.bounding_tangent(temperature)


def _gmres_iterate(A, b, correction_limit, counts, preconditioner, last):
    """``_spd_solve._iterate``'s rule for a nonsymmetric A: power-of-two scaling, right-preconditioned GMRES(50)
    (diagonal, or one AMG V-cycle built on the symmetric part), to ||r||_2 <= CG_RTOL ||b||_2, then up to
    CORRECTION_ROUNDS corrections accepted when max|e| <= correction_limit max|x|, all within iteration_cap(n)
    inner iterations. Returns the solution or None (``last`` then receives the latest iterate)."""
    n = A.shape[0]
    cap = _spd_solve.iteration_cap(n)
    counts.update(unknowns=n, cap=cap, iterations=0, corrections=0, last_correction=None)
    diagonal = A.diagonal()
    largest_load = float(np.max(np.abs(b)))
    if not (_spd_solve.enterable(diagonal) and np.all(np.isfinite(A.data)) and np.isfinite(largest_load)):
        return None
    matrix_exponent, load_exponent = _spd_solve.exponent(float(diagonal.max())), _spd_solve.exponent(largest_load)
    back = load_exponent - matrix_exponent
    A = A.copy()
    A.data = np.ldexp(A.data, -matrix_exponent)
    diagonal = np.ldexp(diagonal, -matrix_exponent)
    b = np.ldexp(b, -load_exponent)
    if preconditioner == "amg":
        from . import _amg
        apply, counts["levels"] = _amg.preconditioner(((A + A.T) * 0.5).tocsr())
    else:
        def apply(r):
            return r / diagonal
    operator = LinearOperator((n, n), matvec=lambda z: A @ apply(z), dtype=float)

    def solve(rhs):
        """(x, converged) by restarted cycles of at most GMRES_RESTART iterations, within the cap left."""
        z = np.zeros(n)
        target = _spd_solve.CG_RTOL * float(np.linalg.norm(rhs))
        if float(np.linalg.norm(rhs)) <= target:
            return z, True
        while counts["iterations"] < cap:
            inner = [0]
            m = min(GMRES_RESTART, cap - counts["iterations"])

            def count(_value):
                inner[0] += 1
            z, info = gmres(operator, rhs, x0=z, rtol=_spd_solve.CG_RTOL, atol=0.0, restart=m, maxiter=1,
                            callback=count, callback_type="pr_norm")
            counts["iterations"] += max(inner[0], 1)
            if not np.all(np.isfinite(z)):
                return apply(z), False
            if info == 0 and float(np.linalg.norm(rhs - operator @ z)) <= target:
                return apply(z), True
        return apply(z), False

    x, converged = solve(b)
    if not converged:
        last.append(np.ldexp(x, back))
        return None
    for _ in range(_spd_solve.CORRECTION_ROUNDS):
        residual = b - A @ x
        if not np.all(np.isfinite(residual)):
            return None
        if not np.any(residual):
            x = np.ldexp(x, back)
            return x if np.all(np.isfinite(x)) else None
        correction, converged = solve(residual)
        counts["corrections"] += 1
        if not converged:
            last.append(np.ldexp(x + correction, back))
            return None
        x = x + correction
        largest = float(np.max(np.abs(x)))
        if not (np.isfinite(largest) and largest > 0.0):
            return None
        counts["last_correction"] = float(np.max(np.abs(correction))) / largest
        if counts["last_correction"] <= correction_limit:
            x = np.ldexp(x, back)
            return x if np.all(np.isfinite(x)) else None
    last.append(np.ldexp(x, back))
    return None


def _solve_directly(matrix, rhs):
    """``matrix``^-1 ``rhs`` by SuperLU, for a Newton matrix of the enthalpy: a positive definite one with its columns scaled, but
    for the change of conductivity between neighbours and flat parts of T(H), whose columns are diagonal. So the
    diagonal gives the pivots, in the order for a symmetric pattern, which fills the factor about half as much as SciPy's
    default. That one stays for a solution whose backward error is above 1e-13."""
    try:
        x = factored(splu, matrix, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.01, options={"SymmetricMode": True}).solve(rhs)
    except RuntimeError:
        return splu(matrix).solve(rhs)
    terms = abs(matrix).sum(axis=1).max() * np.abs(x).max(initial=0.0) + np.abs(rhs).max(initial=0.0)
    if np.abs(matrix @ x - rhs).max(initial=0.0) <= 1e-13 * terms:           # not when it is not finite
        return x
    return splu(matrix).solve(rhs)


class _Directions:
    """The Newton direction of a step: the direct solve of the free block of J at or below
    ``_spd_solve.ITERATIVE_ABOVE`` free nodes (read at each call), or with the consistent mass; above it the reduced
    system A y_N = -R_N, A = W_N D_N^-1 / dt + (sum_r K1^r diag(k_r) + Hc + Rad')_NN, after eliminating the plateau
    nodes P (D = dT/dH = 0): delta_N = D_N^-1 y_N, delta_P = -dt W_P^-1 (R_P + (K + C)_PN y_N)."""

    def __init__(self, n, free, weights, K1r, Hc, radiation, lumped, symmetric, preconditioner):
        self.n, self.free, self.weights, self.K1r, self.Hc = n, free, weights, K1r, Hc
        self.radiation, self.lumped, self.symmetric, self.preconditioner = radiation, lumped, symmetric, preconditioner
        self.iterations = self.inexact = 0
        self.last = {}

    def take(self):
        """The counts since the last call (linear iterations, inexact directions)."""
        out = (self.iterations, self.inexact)
        self.iterations = self.inexact = 0
        return out

    def direct(self, jacobian, R):
        delta = np.zeros(self.n)
        free = self.free
        delta[free] = _solve_directly(jacobian().tocsc()[free][:, free].tocsc(), -R[free])
        return delta

    def __call__(self, T, dT, ks, dt, R, jacobian):
        free = self.free
        if not self.lumped or len(free) <= _spd_solve.ITERATIVE_ABOVE:
            return self.direct(jacobian, R)
        D = dT[free]
        N, P = free[D > 0], free[D == 0]
        C = sum(K @ diags_array(k) for K, k in zip(self.K1r, ks))
        if self.Hc is not None:
            C = C + self.Hc
        if self.radiation is not None:
            C = C + self.radiation.tangent(T)
        C = C.tocsr()
        rows = C[N]
        A = (rows[:, N] + diags_array(self.weights[N] / (dt * dT[N]))).tocsr()
        b = -R[N]
        counts, last = {}, []
        if self.symmetric:
            y = _spd_solve.iterate(A, b, correction_limit=CORRECTION_LIMIT, counts=counts,
                                   preconditioner=self.preconditioner, last=last)
        else:
            y = _gmres_iterate(A, b, CORRECTION_LIMIT, counts, self.preconditioner, last)
        if y is not None and not _spd_solve.residual_measure(A, y, b, np.arange(len(N))) <= _spd_solve.RESIDUAL_LIMIT:
            last.append(y)
            y = None
        self.iterations += int(counts.get("iterations", 0))
        self.last = counts
        if y is None:
            if len(free) <= DIRECT_FALLBACK_NODES or not last:
                return self.direct(jacobian, R)
            y = last[-1]                       # an inexact direction: the line search and relaxation decide
            self.inexact += 1
        delta = np.zeros(self.n)
        delta[N] = y / dT[N]
        if len(P):
            coupling = C[P][:, N] @ y if _COUPLE_PLATEAU else 0.0
            delta[P] = -dt / self.weights[P] * (R[P] + coupling)
        return delta


def _refuse_interior_prescribed(dirichlet, exterior, n):
    """Only exterior nodes may be prescribed (as in solve_transient_heat_3d)."""
    on_exterior = np.zeros(n, dtype=bool)
    on_exterior[np.unique(exterior)] = True
    interior = [node for node in dirichlet if not on_exterior[node]]
    if interior:
        raise ValueError(f"prescribed_temperature: node {interior[0]} is not on the exterior boundary; only exterior "
                         "nodes may be prescribed")


def _constant_conductivity(law):
    """Whether a region's k is one constant (no table, k_s = k_l): its stiffness term is then symmetric."""
    ks, kl = law.ks, law.kl
    return ks.T is None and kl.T is None and ks.k0 == kl.k0


def _stored(stored_steps, count):
    if stored_steps is None:
        return np.arange(count)
    refuse_text("stored_steps", stored_steps)
    try:
        values = list(stored_steps)
    except TypeError:
        raise ValueError("stored_steps must be None or a sequence of time indices") from None
    out = []
    for v in values:
        if isinstance(v, bool) or not isinstance(v, (Integral, np.integer)) or not -count <= int(v) < count:
            raise ValueError(f"stored_steps: {v!r} is not an integer time index in [-{count}, {count})")
        out.append(int(v) % count)
    if not out:
        raise ValueError("stored_steps must name at least one time index")
    return np.unique(out)


def solve_phase_change_heat_3d(mesh, *, regions, time, initial_temperature, prescribed_temperature,
                               heat_source_density=None, inward_heat_flux=None, convection=None, radiation=None,
                               lumped_mass=True, preconditioner="diagonal", stored_steps=None, monitor=None):
    """Transient 3D heat conduction with solid-liquid phase change over material regions, backward Euler, SI.

    mesh: a galerkin.Mesh3D in metres with regions and region_names (every box_mesh has one region, "domain").
    regions: {region name: material} over mesh.region_names exactly, as solve_phase_change_heat_regions takes it
    (inert, or melting with solidus_temperature, liquidus_temperature and volumetric_latent_heat; k and c per phase,
    k(T) tables refused outside their range). time: increasing seconds, at least two. initial_temperature: (N,) K, or
    {region name: K} (each node then starts at the mixture enthalpy of its regions' own values).
    prescribed_temperature: exterior node -> K or callback(time) (an interior node is refused; with an isothermal
    change a value equal to the melting temperature is refused). heat_source_density: None, a constant W/m^3, or
    {region name: W/m^3} naming every region. inward_heat_flux {tag: q_in W/m^2}, convection {tag: (h, T_amb)} and
    radiation {tag: (emissivity in [0, 1], T_amb > 0 K)} are constants on mesh.tagged_faces exterior tags, validated
    as solve_transient_heat_3d validates them (they may share a face; radiation faces are not repeated); other faces
    are insulated. lumped_mass (default True); False (the consistent P1 mass) only without latent heat and without a
    melting range in every region, direct solves only. preconditioner "diagonal" (default) or "amg" (PyAMG) for the
    iterative path above 10,000 free nodes. stored_steps: None (every time) or the time indices whose nodal fields
    and step rates are kept; sums, iteration counts and residual histories are always kept. monitor: None, or
    callback(info) after every Newton iteration with a dict (time_index, time, iteration, residual,
    linear_iterations and inexact_directions of the step so far, elapsed_s of the step, enthalpy: the iterate,
    read-only); an exception it raises stops the solve. A step that does not converge raises
    PhaseChange3DConvergenceError (a ValueError). See docs/packages/galerkin/phase_change3d.md.
    """
    for name, value in (("regions", regions), ("time", time), ("initial_temperature", initial_temperature),
                        ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection), ("radiation", radiation)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh3D):
        raise ValueError("mesh must be a galerkin.Mesh3D")
    if not isinstance(lumped_mass, bool):
        raise ValueError("lumped_mass must be True or False")
    if not isinstance(preconditioner, str) or preconditioner not in PRECONDITIONERS:
        raise ValueError(f"preconditioner must be one of {PRECONDITIONERS}, got {preconditioner!r}")
    if monitor is not None and not callable(monitor):
        raise ValueError("monitor must be None or callable(info)")
    mesh.check()
    if not mesh.num_tets or np.unique(mesh.tets).size != mesh.num_nodes:
        raise ValueError("mesh must contain tetrahedra and every node must belong to a tetrahedron")
    volumes = mesh.volumes()
    if not np.all(np.isfinite(volumes) & (volumes > 0)):
        raise ValueError("mesh tetrahedra must have finite positive volumes")
    refuse_subnormal_volumes(volumes)
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("solve_phase_change_heat_3d needs mesh.regions and mesh.region_names")
    if not isinstance(regions, Mapping):
        raise ValueError("regions must map each of mesh.region_names to its material values")
    names = list(mesh.region_names)
    missing = [k for k in names if k not in regions]
    unknown = [k for k in regions if k not in names]
    if missing or unknown:
        raise ValueError(f"regions must match mesh.region_names exactly; missing {missing}, unknown {unknown}")
    times = np.array(time, dtype=float) if not isinstance(time, (str, bytes)) else None
    if times is None or times.ndim != 1 or len(times) < 2 or not np.all(np.isfinite(times)) \
            or np.any(times < 0) or np.any(np.diff(times) <= 0):
        raise ValueError("time must be a 1D array of at least two finite, nonnegative, strictly increasing seconds")
    stored_index = _stored(stored_steps, len(times))
    n = mesh.num_nodes
    by_region = None
    if isinstance(initial_temperature, Mapping):
        missing = [k for k in names if k not in initial_temperature]
        unknown = [k for k in initial_temperature if k not in names]
        if missing or unknown:
            raise ValueError(f"initial_temperature by region must name every region of mesh.region_names exactly; "
                             f"missing {missing}, unknown {unknown}")
        by_region = {k: _real(initial_temperature[k], f"initial_temperature[{k!r}]") for k in names}
        T0 = None
    else:
        T0 = np.array(initial_temperature, dtype=float)
        if T0.shape != (n,) or not np.all(np.isfinite(T0)):
            raise ValueError(f"initial_temperature must be finite with shape ({n},) or map region names to K")
    if heat_source_density is None:
        sources = dict.fromkeys(names, 0.0)
    elif isinstance(heat_source_density, Mapping):
        missing = [k for k in names if k not in heat_source_density]
        unknown = [k for k in heat_source_density if k not in names]
        if missing or unknown:
            raise ValueError(f"heat_source_density by region must name every region of mesh.region_names exactly; "
                             f"missing {missing}, unknown {unknown}")
        sources = {k: _real(heat_source_density[k], f"heat_source_density[{k!r}]") for k in names}
    else:
        sources = dict.fromkeys(names, _real(heat_source_density, "heat_source_density"))

    dirichlet = dirichlet_map(prescribed_temperature, n)
    exterior = mesh.boundary_faces()
    _refuse_interior_prescribed(dirichlet, exterior, n)
    fixed = np.array(list(dirichlet), dtype=int)
    free = np.setdiff1d(np.arange(n), fixed)
    samples = list(natural_faces(mesh, exterior, dirichlet, inward_heat_flux, convection))
    Hc, G, B = boundary_system(samples, np.zeros(n, dtype=int), np.zeros(1))
    if not any(kind == "convection" for kind, *_ in samples):
        Hc = None
    if radiation is not None and isinstance(radiation, Mapping):
        for tag, value in radiation.items():
            if isinstance(value, (tuple, list)) and len(value) == 2 and (callable(value[0]) or callable(value[1])):
                raise ValueError(f"radiation on {tag!r}: emissivity and ambient temperature must be constants "
                                 "(solve_phase_change_heat_3d takes no callback)")
    surface = surface_radiation_3d(mesh, exterior, dirichlet, radiation)
    rad = _Radiation(surface) if surface is not None and surface.active else None

    system = _region_system(mesh, names, lumped_mass)
    edges, K1r, wr, Mr, cells = system
    # F = sum_r Q_r w^r: the exact integral of a constant Q against each P1 hat, Q V/4 per vertex (its own sum, not
    # the lumped weights)
    density = np.array([sources[name] for name in names])[np.asarray(mesh.regions)]
    F = np.bincount(mesh.tets.ravel(), weights=np.repeat(density * volumes / 4.0, 4), minlength=n)
    if not lumped_mass:
        for name in names:
            spec = regions[name]
            if isinstance(spec, Mapping) and ("solidus_temperature" in spec or "liquidus_temperature" in spec):
                latent = spec.get("volumetric_latent_heat", 0.0)
                same = spec.get("solidus_temperature") == spec.get("liquidus_temperature")
                if not (isinstance(latent, (Integral, float)) and float(latent) == 0.0 and same):
                    raise ValueError(f"lumped_mass=False is refused with latent heat or a melting range (regions"
                                     f"[{name!r}]): the consistent mass is kept only for problems without latent heat")

    def touching(node_id):
        return sorted(names[r] for r in range(len(names)) if wr[r, node_id] > 0)

    check_region_start(regions, by_region, T0, dirichlet, times, fixed, touching)
    if rad is not None:
        start = T0 if T0 is not None else None
        if start is not None and np.any(~(start[rad.nodes] > 0)):
            raise ValueError("radiation needs absolute temperatures > 0 K on radiating nodes; initial_temperature "
                             f"gives {float(np.min(start[rad.nodes]))!r} K")
        if by_region is not None and any(v <= 0 for v in by_region.values()):
            raise ValueError("radiation needs absolute temperatures > 0 K; initial_temperature gives "
                             f"{min(by_region.values())!r} K")
        for t in times:
            values = sample_dirichlet(dirichlet, t)
            if len(values) and np.any(values <= 0):
                raise ValueError(f"radiation needs absolute temperatures > 0 K; prescribed_temperature gives "
                                 f"{float(values.min())!r} K at time {float(t)!r}")
    ambient = [float(value[1]) for kind, _, _, value in samples if kind == "convection"]
    if rad is not None:
        ambient += rad.levels

    symmetric = all(_constant_conductivity(RegionLaw(name, regions[name], 0.0)) for name in names)
    weights = wr.sum(axis=0)
    directions = _Directions(n, free, weights, K1r, Hc, rad, lumped_mass, symmetric, preconditioner)
    keep = _Record(n, names, times, stored_index, fixed, F, G, wr, directions)

    watch = None
    if monitor is not None:
        def watch(i, iteration, r, H):
            view = H.view()
            view.flags.writeable = False
            monitor(dict(time_index=int(i), time=float(times[i]), iteration=int(iteration), residual=float(r),
                         linear_iterations=int(directions.iterations), inexact_directions=int(directions.inexact),
                         elapsed_s=_time.monotonic() - keep.step_started, enthalpy=view))
    limits = (MAX_ITERATIONS, ITERATIONS_PER_NODE, MAX_HALVINGS, RELAXATION_STEPS, BALANCE_TOLERANCE,
              balance_kept)
    out = advance(names, mesh.tets, system, F, regions, times, T0 if T0 is not None else np.zeros(n), dirichlet,
                  lambda t, i: sample_dirichlet(dirichlet, t), G, Hc, B, lumped_mass, limits,
                  PhaseChange3DConvergenceError, by_region=by_region, ambient=ambient,
                  driven=bool(np.any(G) or np.any(F)), radiation=rad, linear=directions, monitor=watch, record=keep)
    hist = out["hist"]
    bounds = _temperature_bounds(keep, mesh, by_region, ambient, sources, inward_heat_flux, convection, samples, edges,
                                 regions, names, lumped_mass)
    result = keep.result(mesh, regions, names, hist, out, bounds)
    _warn_outside(bounds)
    return result


#: the bound check's tolerance, a fraction of the run's temperature scale max(|T_lo|, |T_hi|, T_hi - T_lo)
BOUND_TOLERANCE = 1e-9
#: an off-diagonal stiffness entry counts as positive (an obtuse dihedral angle) above this fraction of the largest
OBTUSE_FRACTION = 1e-12


def _smallest_conductivity(regions, names):
    """(R,) the smallest conductivity value of each region, over its phases and table points (W/(m K))."""
    values = []
    for name in names:
        law = RegionLaw(name, regions[name], 0.0)
        values.append(min(float(np.min(k.k)) if k.T is not None else float(k.k0) for k in (law.ks, law.kl)))
    return np.array(values)


def _face_regions(mesh, faces):
    """(F,) the region of the tetrahedron behind each exterior face (node ids encoded in one int64 key), or None
    above 2,097,151 nodes, where the key does not fit (the caller then takes the smallest k of every region)."""
    n = mesh.num_nodes
    if n ** 3 >= 2 ** 63:
        return None
    local = np.array([[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]])
    key_of = lambda tri: np.ravel_multi_index(np.sort(tri, axis=1).T.astype(np.int64), (n, n, n))
    keys = key_of(mesh.tets[:, local].reshape(-1, 3))
    order = np.argsort(keys, kind="stable")
    found = order[np.searchsorted(keys[order], key_of(np.asarray(faces)))]
    return np.asarray(mesh.regions)[found // 4]


def _temperature_bounds(keep, mesh, by_region, ambient, sources, inward_heat_flux, convection, samples, edges,
                        regions, names, lumped_mass):
    """The range of the start, prescribed and ambient temperatures, the checked sides, the run's extremes and the
    known causes of an excursion that apply (PhaseChange3DBoundWarning)."""
    given = [keep.start_min, keep.start_max, *ambient]
    if by_region is not None:
        given += list(by_region.values())
    d = np.array(keep.d, dtype=float)
    if d.size:
        given += [float(d.min()), float(d.max())]
    lower, upper = float(min(given)), float(max(given))
    fluxes = [float(v) for v in (inward_heat_flux or {}).values()]
    q = list(sources.values())
    lower_checked = all(v >= 0 for v in q) and all(v >= 0 for v in fluxes)
    upper_checked = all(v <= 0 for v in q) and all(v <= 0 for v in fluxes)
    causes, detail = [], []
    largest = max((float(np.max(np.abs(ew))) for _, _, ew in edges if len(ew)), default=0.0)
    positive = sum(int(np.count_nonzero(ew > OBTUSE_FRACTION * largest)) for _, _, ew in edges)
    if positive:
        causes.append("obtuse")
        detail.append(f"obtuse: {positive} positive off-diagonal stiffness entries (dihedral angles above 90 "
                      "degrees); refine or regularise the mesh")
    # natural_faces yields one convection sample per tag, in the order of the convection mapping
    convective = [(faces, value) for kind, faces, _, value in samples if kind == "convection"]
    if convective:
        k_region = _smallest_conductivity(regions, names)
        worst, where = 0.0, None
        for tag, (faces, (h, _)) in zip(list(convection), convective):
            p = mesh.nodes[faces]
            dx = np.max(np.linalg.norm(p - np.roll(p, 1, axis=1), axis=2), axis=1)
            behind = _face_regions(mesh, faces)              # the region of the tetrahedron behind each face
            k = k_region[behind] if behind is not None else k_region.min()
            ratio = float(np.max(h * dx / k))
            if ratio > worst:
                worst, where = ratio, tag
        if worst > 1.0:
            causes.append("convection")
            detail.append(f"convection: h dx/k = {worst:.3g} > 1 on {where!r} (the consistent face mass); refine at "
                          "that face: about h dx/k <= 1 is needed near an edge where the surface temperature jumps, "
                          "and above it the heat through the face can be wrong by a multiple")
    if not lumped_mass:
        causes.append("consistent mass")
        detail.append("consistent mass: lumped_mass=False; use the lumped mass")
    tol = BOUND_TOLERANCE * max(abs(lower), abs(upper), upper - lower)
    return dict(lower=lower, upper=upper, lower_checked=bool(lower_checked), upper_checked=bool(upper_checked),
                minimum=keep.extremes[0], maximum=keep.extremes[2], minimum_at=keep.extremes[1],
                maximum_at=keep.extremes[3], causes=tuple(causes), _detail=tuple(detail), _tolerance=tol)


def _warn_outside(bounds):
    tol = bounds["_tolerance"]
    for side, checked, value, bound, at, past in (
            ("lower", bounds["lower_checked"], bounds["minimum"], bounds["lower"], bounds["minimum_at"],
             bounds["minimum"] < bounds["lower"] - tol),
            ("upper", bounds["upper_checked"], bounds["maximum"], bounds["upper"], bounds["maximum_at"],
             bounds["maximum"] > bounds["upper"] + tol)):
        if checked and past:
            why = "; ".join(bounds["_detail"]) if bounds["_detail"] else "none of the known causes applies to this run"
            warnings.warn(f"temperature outside the given bounds: {side} side, {value!r} K at node {at[0]} at time "
                          f"index {at[1]}, beyond the {side} bound {bound!r} K of the start, prescribed and ambient "
                          f"temperatures (no heat is added or removed on that side). Possible causes in this run: {why}",
                          PhaseChange3DBoundWarning, stacklevel=3)


class _Record:
    """What a 3D solve keeps per step: the nodal fields at the stored times, the sums always."""

    def __init__(self, n, names, times, stored_index, fixed, F, G, wr, directions):
        self.n, self.names, self.times, self.fixed, self.F, self.G, self.wr = n, names, times, fixed, F, G, wr
        self.stored = set(int(i) for i in stored_index)
        self.directions = directions
        self.fields = dict(T=[], H=[], f=[], index=[])
        self.rates = {name: [] for name in _RATES}
        self.rate_index = []
        self.totals = {name: [] for name in _TOTALS}
        self.magnitude, self.imbalance, self.region_rate = [], [], []
        self.stored_heat, self.latent, self.sensible, self.melted = [], [], [], []
        self.d, self.linear, self.inexact = [], [], []
        self.step_started = _time.monotonic()
        self.context = None
        self.extremes = None
        self.start_min = self.start_max = None

    def begin(self, context):
        self.context = context
        laws, wr = context["laws"], context["weights_by_region"]
        latent_weight = np.array([wr[r] * law.latent for r, law in enumerate(laws)])
        range_weight = np.array([wr[r] * float(law.phase_change) for r, law in enumerate(laws)])
        self.mix = np.where(latent_weight.sum(axis=0) > 0, latent_weight, range_weight)
        self.mix_total = self.mix.sum(axis=0)
        self.Hr_previous = self._time_fields(0, context["H"], context["T"], context["d"])
        self.directions.take()
        self.step_started = _time.monotonic()

    def _time_fields(self, i, H, T, d):
        """The per-time sums (stored, latent and sensible heat, melted volume), and the nodal fields at a stored
        time; returns the region enthalpies (R, N)."""
        node, laws, wr = self.context["node"], self.context["laws"], self.wr
        low, high = int(np.argmin(T)), int(np.argmax(T))
        if self.extremes is None:
            self.start_min, self.start_max = float(T[low]), float(T[high])
            self.extremes = [float(T[low]), (low, i), float(T[high]), (high, i)]
        else:
            if T[low] < self.extremes[0]:
                self.extremes[0:2] = [float(T[low]), (low, i)]
            if T[high] > self.extremes[2]:
                self.extremes[2:4] = [float(T[high]), (high, i)]
        Hr, f = node.region_enthalpy(H, T)
        R = len(laws)
        stored_r = [float(np.sum(wr[r] * Hr[r])) for r in range(R)]
        latent = [float(np.sum(wr[r] * laws[r].latent * f[r])) for r in range(R)]
        self.stored_heat.append(float(np.sum(wr.sum(axis=0) * H)) if self.context["lumped"] else
                                float(sum(np.sum(self.context["masses"][r] @ Hr[r]) for r in range(R))))
        self.latent.append(latent)
        self.sensible.append([a - b for a, b in zip(stored_r, latent)])
        self.melted.append([float(np.sum(wr[r] * f[r])) if laws[r].phase_change else 0.0 for r in range(R)])
        self.d.append(np.asarray(d, dtype=float))
        if i in self.stored:
            safe = np.where(self.mix_total > 0, self.mix_total, 1.0)
            fraction = np.where(self.mix_total > 0, (self.mix * f).sum(axis=0) / safe, 0.0)
            self.fields["T"].append(T.copy())
            self.fields["H"].append(H.copy())
            self.fields["f"].append(fraction)
            self.fields["index"].append(i)
        return Hr

    def step(self, i, H, T, storage, R, reaction, parts, d, iterations, norms, dt):
        n = self.n
        conv, rad = parts if parts is not None else (None, None)
        zero = np.zeros(n)
        convective = conv if conv is not None else zero
        radiative = rad if rad is not None else zero
        out_c = (conv + rad) if (conv is not None and rad is not None) else \
            (conv if conv is not None else (rad if rad is not None else zero))
        # the step's imbalance as the solve judges it (galerkin._phase_change_regions.advance)
        self.imbalance.append(float(storage.sum() - (self.F.sum() + reaction.sum() - self.G.sum() - out_c.sum())))
        rates = (self.F, reaction, storage, self.G, convective, radiative)
        for name, value in zip(_TOTALS, rates):
            self.totals[name].append(float(value.sum()))
        self.magnitude.append(float(sum(np.abs(v).sum() for v in rates)))
        Hr = self._time_fields(i, H, T, d)
        self.region_rate.append([float(np.sum(self.wr[r] * (Hr[r] - self.Hr_previous[r]))) / dt
                                 for r in range(len(self.names))])
        self.Hr_previous = Hr
        linear, inexact = self.directions.take()
        self.linear.append(linear)
        self.inexact.append(inexact)
        if i in self.stored:
            self.rate_index.append(i)
            for name, value in zip(_RATES, (self.F, reaction, R, storage, self.G, convective, radiative)):
                self.rates[name].append(np.array(value, dtype=float))
        self.step_started = _time.monotonic()

    def result(self, mesh, regions, names, hist, out, bounds):
        n, R = self.n, len(names)
        Nt = len(self.times)

        def nodal(rows):
            return np.array(rows) if rows else np.zeros((0, n))
        latent, sensible = np.array(self.latent), np.array(self.sensible)
        result = PhaseChange3DResult(
            time=self.times, stored_time_index=np.array(self.fields["index"], dtype=int),
            stored_step_index=np.array(self.rate_index, dtype=int),
            temperature=nodal(self.fields["T"]), liquid_fraction=nodal(self.fields["f"]),
            volumetric_enthalpy=nodal(self.fields["H"]),
            **{name: nodal(self.rates[name]) for name in _RATES},
            **{name: np.array(self.totals[name]) for name in _TOTALS},
            heat_rate_magnitude=np.array(self.magnitude), heat_imbalance=np.array(self.imbalance),
            region_heat_storage_rate=np.array(self.region_rate).reshape(Nt - 1, R),
            stored_heat=np.array(self.stored_heat), latent_heat=latent.reshape(Nt, R),
            sensible_heat=sensible.reshape(Nt, R), melted_volume=np.array(self.melted).reshape(Nt, R),
            prescribed_node_ids=self.fixed, prescribed_temperature=np.array(self.d).reshape(Nt, len(self.fixed)),
            node_coordinates=mesh.nodes.copy(), tets=mesh.tets.copy(),
            regions=MappingProxyType({name: frozen_material(regions[name]) for name in names}),
            iteration_count=np.array(hist["its"], dtype=int), linear_iterations=np.array(self.linear, dtype=int),
            inexact_directions=np.array(self.inexact, dtype=int), newton_residuals=tuple(hist["res"]),
            temperature_bounds=MappingProxyType({k: v for k, v in bounds.items() if not k.startswith("_")}))
        kirchhoff = out["kirchhoff"]
        object.__setattr__(result, "_kirchhoff", lambda T: kirchhoff(np.asarray(T, dtype=float))[0])
        object.__setattr__(result, "_tet_regions", np.asarray(mesh.regions).copy())
        return result
