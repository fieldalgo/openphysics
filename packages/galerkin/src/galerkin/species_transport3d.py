# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Transport of diluted species with mass-action reactions on 3D tetrahedral meshes.

The 3D twin of ``galerkin.species_transport``: N species ``c_i`` (mol/m^3) obey, in the advective form,

    dc_i/dt + u . grad c_i - div(D_i grad c_i) = R_i(c, T) + s_i,     R_i = sum_j nu_ij r_j,

with mass-action rates ``r_j = k_f,j prod_i c_i^a_ij - k_r,j prod_i c_i^b_ij``. Every unknown is P1 on the
tetrahedra of a ``galerkin.mesh3d.Mesh3D``. The records (``DilutedSpecies``, ``MassActionReaction``,
``ArrheniusRateConstant``, ``MassTransfer``), the warnings and the error are those of ``galerkin.species_transport``;
the kinetics, Newton with species scales, TR-BDF2 with its error control and SUPG weight, the balance tables and the
steady-level rule are the same code (``galerkin._species_core``). Boundary data are given per face tag of
``mesh.tagged_faces``; the sign conventions are those of the 2D engine (diffusive fluxes ``n . D grad c``, positive
into the body).

Quadrature (registration amendment 1, item 11): volume integrals by the symmetric 4-point rule of degree 2 (weights
V/4), so the mass matrix is the consistent one; face integrals by Dunavant's 6-point rule of degree 4. A flow result's
P2 velocity is evaluated by its P2 interpolant at the volume points and its P2 trace on the faces; a nodal array by
its P1 interpolant; a callback at the points themselves. SUPG's tau uses the centroid velocity, as in 2D, with the
streamline length ``2 |u| / sum_a |u . grad lambda_a|`` (Tezduyar and Osawa 2000, Eq. (54)).

Linear solves: ``"direct"`` (SuperLU, minimum-degree ordering on A + A^T), ``"gmres"`` (SciPy's GMRES, restart 50,
preconditioned by SciPy's ``spilu`` with drop_tol 1e-5 and fill_factor 15, to 1e-12 of the right-hand side in at
most 2000 iterations) or ``"auto"`` (direct up to ``MAX_DIRECT_UNKNOWNS`` unknowns, nodes times species; GMRES
above). Balances are totals (mol/s, or mol per step), with the terms of the 2D engine.
"""
from collections.abc import Mapping
from dataclasses import dataclass
import inspect
from types import MappingProxyType
import warnings

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, gmres
from .core.solve import spilu, splu

from . import _p1_transport as p1
from . import _species_core as core
from . import _time_data
from ._public import ResultSurface
from .core.quadrature import triangle_symmetric_rule
from .mesh3d import Mesh3D

__all__ = ["InflowFluxPecletWarning", "SpeciesTransport3DResult", "TransientSpeciesTransport3DResult",
           "solve_species_transport_3d", "MAX_DIRECT_UNKNOWNS", "INFLOW_FLUX_PECLET_LIMIT", "MAX_ESTIMATED_MEMORY",
           "MAX_STEP_SHARE", "NEGATIVE_CONCENTRATION_TOLERANCE"]


class InflowFluxPecletWarning(core.InflowWithoutInletValueWarning):
    """A face where the velocity enters gives some species neither a prescribed concentration nor a mass transfer,
    and the cell Peclet number of the tetrahedra on it is above ``INFLOW_FLUX_PECLET_LIMIT``: a diffusive flux (or no
    condition) there is not coercive in the advective form, and the solution can be wrong by its own size (S3c of the
    validation: L2 errors 0.73 and 1.59 at cell Peclet numbers 4 and 10)."""


#: the cell Peclet number u h / (2 D_u) of the tetrahedra on an inflow face without an inlet value above which
#: solve_species_transport_3d warns with InflowFluxPecletWarning. In the advective form the inflow face adds
#: -1/2 int |u.n| c^2 to the energy; on the face's elements diffusion gives about D c^2 / h per unit area, and the face
#: term |u.n| c^2, so the ratio is 2 Pe and the face term wins above Pe of about 1. Measured on S3c's case (one species,
#: D0, fluxes on every face, n = 4 and 8): order 1.98 at Pe 0.5 and 0.25, 1.81 at 2 and 1.0, 1.14 at 4 and 2.
INFLOW_FLUX_PECLET_LIMIT = 1.0
#: a solved concentration below -this share of its own species' largest |c| warns (``NegativeConcentrationWarning``),
#: as in 2D; read when a solve calls
NEGATIVE_CONCENTRATION_TOLERANCE = 1e-3
#: the default bound of an adaptive step, as a share of the output interval it lies in, as in 2D (read when a solve
#: calls): without it a source pulse of 0.4 s at t = 5 in outputs [0, 10] added nothing (independent review,
#: 2026-12-25)
MAX_STEP_SHARE = 1.0 / 8.0

#: the largest system (nodes times species) that ``linear_solver="auto"`` solves by sparse LU (registration
#: amendment 1, item 10: set from the reviewer's measurements, 7e7 nonzeros of the factors and 47 s at 59,000 nodes)
MAX_DIRECT_UNKNOWNS = 50_000

#: the largest memory (bytes) a solve may need by the estimate below before it is refused, read when a solve starts:
#: the registration's 8 GB (S7c)
MAX_ESTIMATED_MEMORY = 8e9
#: the estimate's bytes per tetrahedron, per species and per species squared (the Jacobian's element entries), fitted
#: to measured peaks (2026-12-23, one thread): one species at 162,000 and 705,894 tetrahedra (0.59 and 2.22 GB, about
#: 3.0 kB each, GMRES) and three species at 24,576 tetrahedra (0.51 GB, S3a)
_BYTES_PER_TET = (2.1e3, 1.0e3)

#: Newton's stopping tolerance on the species-scaled residual, read when a solve starts (the 2D engine's value)
NEWTON_TOLERANCE = core.NEWTON_TOLERANCE

#: the steady closure check's share of the largest balance term (the 2D engine's value), read when a solve starts
STEADY_CLOSURE_LIMIT = core.STEADY_CLOSURE_LIMIT

#: GMRES: relative tolerance of the true residual, restart length, iteration cap, ILU drop tolerance and fill factor
GMRES_TOLERANCE = 1e-12
GMRES_RESTART = 50
GMRES_MAX_ITERATIONS = 2000
ILU_DROP_TOLERANCE = 1e-5
ILU_FILL_FACTOR = 15

# the symmetric 4-point rule of degree 2 on the tetrahedron, barycentric (q, a); weights V/4 each
_A, _B = 0.5854101966249685, 0.1381966011250105
RULE = np.full((4, 4), _B)
np.fill_diagonal(RULE, _A)
RULE.flags.writeable = False
# phi_a(q) phi_b(q) at the rule's points, (q, a*4 + b)
_PHI_PHI = (RULE[:, :, None] * RULE[:, None, :]).reshape(4, 16)
# Dunavant's 6-point rule of degree 4 on a face: barycentric (6, 3), weights summing to 1
FACE_RULE, FACE_WEIGHTS = triangle_symmetric_rule(4)
# the local edges of a tetrahedron, as galerkin.quadratic_mesh3d orders its midpoints, and of a face
_TET_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
_FACE_EDGES = ((0, 1), (1, 2), (2, 0))


def _einsum(*operands):
    """``numpy.einsum``, with contraction-order optimisation for three or more operands."""
    return np.einsum(*operands, optimize=len(operands) > 3)


def _p2_coefficients(bary, edges):
    """P2 shape values at barycentric points (q, n): vertex functions l (2 l - 1), then edge functions 4 l_a l_b."""
    vertex = bary * (2 * bary - 1)
    edge = np.stack([4 * bary[:, a] * bary[:, b] for a, b in edges], axis=1)
    return vertex, edge


_P2_VERTEX, _P2_EDGE = _p2_coefficients(RULE, _TET_EDGES)
_P2_CENTROID_VERTEX, _P2_CENTROID_EDGE = _p2_coefficients(np.full((1, 4), 0.25), _TET_EDGES)
_FACE_P2_VERTEX, _FACE_P2_EDGE = _p2_coefficients(FACE_RULE, _FACE_EDGES)


@dataclass(frozen=True, kw_only=True)
class SpeciesTransport3DResult(ResultSurface):
    """A steady solution, or one state of a transient run (its ``balance`` is then that step's). ``linear_solver``
    is the path the solve took (``"direct"`` or ``"gmres"``)."""
    species: tuple
    concentration: Mapping
    reaction_rate: np.ndarray
    reaction_heat_source_density: np.ndarray | None
    balance: Mapping
    minimum_concentration: Mapping
    negative_node_count: Mapping
    maximum_cell_peclet_number: float
    iteration_count: int
    relative_residual: float
    linear_solver: str

    coordinate_system = "cartesian"
    BASIS = "3d"
    UNITS = MappingProxyType({"concentration": "mol/m^3", "reaction_rate": "mol/(m^3 s)",
                              "reaction_heat_source_density": "W/m^3", "minimum_concentration": "mol/m^3",
                              "maximum_cell_peclet_number": "1", "relative_residual": "1",
                              "balance": "mol/s (steady) or mol per step (transient)"})


@dataclass(frozen=True, kw_only=True)
class TransientSpeciesTransport3DResult(ResultSurface):
    """``time (K+1,)`` and ``states`` (index 0 the initial state), the accepted step sizes, the accepted and
    rejected step counts (``rejected_steps`` includes the ``probe_cut_steps``, the adaptive steps the time-data probe
    cut), ``time_step_limit (K,)``, the bound of the steps in each output interval (a fixed run without
    ``time_step_limit``: the interval), and ``balance`` summed over the run's steps, with ``first_instant_inflow``,
    what the prescribed nodes take up at the first time, as in 2D."""
    time: np.ndarray
    states: tuple
    step_sizes: np.ndarray
    accepted_steps: int
    rejected_steps: int
    probe_cut_steps: int
    time_step_limit: np.ndarray
    balance: Mapping

    coordinate_system = "cartesian"
    BASIS = "3d"
    UNITS = MappingProxyType({"time": "s", "step_sizes": "s", "time_step_limit": "s", "balance": "mol over the run"})


# ---- geometry -------------------------------------------------------------------------------------------------

class _Tetrahedra:
    """P1 geometry of a tetrahedral mesh: volumes, barycentric gradients (T, 4, 3), the rule's points (T, 4, 3) and
    the centroids."""

    def __init__(self, nodes, tets):
        self.nodes = np.asarray(nodes, dtype=float)
        self.tets = np.asarray(tets, dtype=np.int64)
        p = self.nodes[self.tets]                                         # (T, 4, 3)
        d = p[:, 1:] - p[:, :1]                                           # rows p_k - p_0
        det = np.linalg.det(d)
        if np.any(det <= 0):
            raise ValueError("tetrahedra must be positively oriented with positive volume")
        self.volume = det / 6.0
        inv = np.linalg.inv(d)                                            # columns: grads of lambda_1..3
        g = np.transpose(inv, (0, 2, 1))
        self.gradients = np.concatenate([-g.sum(axis=1, keepdims=True), g], axis=1)    # (T, 4, 3)
        self.centroids = p.mean(axis=1)
        self.points = _einsum("qa,tai->tqi", RULE, p)

    def stiffness(self, tensor):
        """``V G D G^T`` per tetrahedron, ``tensor (T, 3, 3)``: ``(T, 4, 4)``."""
        g = self.gradients
        return self.volume[:, None, None] * _einsum("tai,tij,tbj->tab", g, tensor, g)

    def mass(self):
        """The consistent P1 mass ``V/20 (1 + I)``: ``(T, 4, 4)``."""
        return self.volume[:, None, None] / 20.0 * (np.ones((4, 4)) + np.eye(4))

    def at_points(self, nodal):
        """Values of a nodal field (N, ...) at the rule's points of every tetrahedron: (T, 4, ...)."""
        return _einsum("qa,ta...->tq...", RULE, np.asarray(nodal)[self.tets])


def _keys(sorted_triples, n):
    return (sorted_triples[:, 0] * n + sorted_triples[:, 1]) * n + sorted_triples[:, 2]


# ---- input checks ---------------------------------------------------------------------------------------------

def _tensor(value, name):
    a = np.asarray(value, dtype=float)
    if a.shape == ():
        return core.real(value, name, positive=True) * np.eye(3)
    if a.shape != (3, 3) or not np.all(np.isfinite(a)) or np.abs(a - a.T).max() > 1e-12 * np.abs(a).max():
        raise ValueError(f"{name} must be a positive scalar or a symmetric 3x3 tensor")
    if np.min(np.linalg.eigvalsh(a)) <= 0:
        raise ValueError(f"{name} must be positive definite")
    return a


# ---- velocity -------------------------------------------------------------------------------------------------

class _Velocity:
    """The velocity at the rule's points (``(T, 4, 3)``), the centroids (``(T, 3)``) and its divergence at the
    points, at a time; and its trace on faces."""

    def __init__(self, mesh, geo, value, transient):
        self.kind = "none"
        self.geo, self.transient, self.cache = geo, transient, {}
        if value is None:
            return
        from .navier_stokes3d import NavierStokes3DResult
        from .stokes3d import Stokes3DResult
        if isinstance(value, (Stokes3DResult, NavierStokes3DResult)):
            flow = value.mesh.linear_mesh
            if (flow.nodes.shape != mesh.nodes.shape or not np.array_equal(flow.nodes, mesh.nodes)
                    or flow.tets.shape != mesh.tets.shape or not np.array_equal(flow.tets, mesh.tets)):
                raise ValueError("advection_velocity: the flow result is on another mesh")
            self._p2(value, mesh)
            return
        if not callable(value) and getattr(value, "mesh", None) is not None and hasattr(value, "velocity"):
            raise ValueError("advection_velocity: a flow result must be a galerkin.stokes3d or "
                             "galerkin.navier_stokes3d result on the same mesh")
        if callable(value):
            n_args = len(inspect.signature(value).parameters)
            if n_args != (4 if transient else 3):
                raise ValueError(f"advection_velocity: a callback takes (x, y, z{', t' if transient else ''})")
            self.kind, self.callback = "callback", value
            return
        a = np.asarray(value, dtype=float)
        if a.shape == (3,) and np.all(np.isfinite(a)):
            self.kind, self.constant = "constant", a
            return
        if a.shape == (mesh.nodes.shape[0], 3) and np.all(np.isfinite(a)):
            self.kind, self.nodal = "nodal", a
            self.mid = geo.at_points(a)
            self.centroid = a[geo.tets].mean(axis=1)
            self.div = np.repeat(_einsum("tai,tai->t", a[geo.tets], geo.gradients)[:, None], 4, axis=1)
            return
        raise ValueError("advection_velocity must be None, a 3-vector, an (N, 3) nodal array, a callback (x, y, z[, t]) "
                         "or a Stokes3D/NavierStokes3D result on the same mesh")

    def _p2(self, value, mesh):
        u = np.asarray(value.velocity, dtype=float)
        edges = np.sort(np.asarray(value.edges, dtype=np.int64), axis=1)
        n = mesh.nodes.shape[0]
        self.edge_keys = edges[:, 0] * n + edges[:, 1]
        self.edge_order = np.argsort(self.edge_keys, kind="stable")
        self.sorted_keys = self.edge_keys[self.edge_order]
        self.values, self.n = u, n
        t = self.geo.tets
        ids = np.stack([self.edge_index(t[:, a], t[:, b]) for a, b in _TET_EDGES], axis=1)   # (T, 6)
        vert = u[t]                                                      # (T, 4, 3)
        mid = u[n + ids]                                                 # (T, 6, 3)
        self.kind = "p2"
        self.mid = _einsum("qa,tai->tqi", _P2_VERTEX, vert) + _einsum("qe,tei->tqi", _P2_EDGE, mid)
        self.centroid = (_einsum("qa,tai->tqi", _P2_CENTROID_VERTEX, vert)
                         + _einsum("qe,tei->tqi", _P2_CENTROID_EDGE, mid))[:, 0]
        g = self.geo.gradients
        lam = RULE
        div = np.zeros((len(t), 4))
        for q in range(4):
            for a in range(4):                                           # vertex functions: (4 l_a - 1) grad l_a
                div[:, q] += (4 * lam[q, a] - 1) * _einsum("ti,ti->t", vert[:, a], g[:, a])
            for e, (a, b) in enumerate(_TET_EDGES):                      # edge functions: 4 (l_a grad l_b + l_b grad l_a)
                grad = 4 * (lam[q, a] * g[:, b] + lam[q, b] * g[:, a])
                div[:, q] += _einsum("ti,ti->t", mid[:, e], grad)
        self.div = div

    def edge_index(self, a, b):
        """The P2 midpoint index (into the flow result's ``edges``) of the edges (a, b)."""
        lo, hi = np.minimum(a, b).astype(np.int64), np.maximum(a, b).astype(np.int64)
        key = lo * self.n + hi
        where = np.searchsorted(self.sorted_keys, key)
        where = np.minimum(where, len(self.sorted_keys) - 1)
        if not np.array_equal(self.sorted_keys[where], key):
            raise ValueError("advection_velocity: the flow result has no midpoint on an edge of the mesh")
        return self.edge_order[where]

    def call(self, points, time):
        x, y, z = points[..., 0], points[..., 1], points[..., 2]
        u = np.asarray(self.callback(x, y, z, time) if self.transient else self.callback(x, y, z), dtype=float)
        u = np.broadcast_to(u, points.shape).copy() if u.shape != points.shape else u
        if not np.all(np.isfinite(u)):
            raise ValueError("advection_velocity: the callback returned non-finite values")
        return u

    def at(self, time, divergence=False):
        """``(velocity at the rule's points (T, 4, 3), centroid velocity (T, 3), divergence at the points (T, 4))``."""
        T = len(self.geo.tets)
        if self.kind == "none":
            return np.zeros((T, 4, 3)), np.zeros((T, 3)), np.zeros((T, 4))
        if self.kind == "constant":
            return (np.broadcast_to(self.constant, (T, 4, 3)).copy(), np.broadcast_to(self.constant, (T, 3)).copy(),
                    np.zeros((T, 4)))
        if self.kind in ("p2", "nodal"):
            return self.mid, self.centroid, self.div
        key = (float(time), bool(divergence))
        if key in self.cache:              # a step evaluates each stage time several times; the arrays are read-only
            return self.cache[key]
        if len(self.cache) >= 8:
            self.cache.pop(next(iter(self.cache)))
        self.cache[key] = self.evaluate(time, divergence)
        return self.cache[key]

    def evaluate(self, time, divergence):
        geo = self.geo
        T = len(geo.tets)
        mid = self.call(geo.points, time)
        cen = self.call(geo.centroids, time)
        if not divergence:
            return mid, cen, np.zeros((T, 4))
        # divergence of a callback by central differences at the points, step 1e-6 of the element size
        h = 1e-6 * np.cbrt(geo.volume)[:, None]
        e = np.zeros_like(geo.points)
        div = np.zeros((T, 4))
        for axis in range(3):
            e[...] = 0.0
            e[..., axis] = h
            div += (self.call(geo.points + e, time)[..., axis] - self.call(geo.points - e, time)[..., axis]) / (2 * h)
        return mid, cen, div

    def on_faces(self, faces, pts, time, trace="p2"):
        """The velocity at the face rule's points (F, 6, 3): the P2 trace of a flow result, the P1 trace of a nodal
        array, a callback at the points."""
        if self.kind == "none":
            return np.zeros(pts.shape)
        if self.kind == "constant":
            return np.broadcast_to(self.constant, pts.shape).copy()
        if self.kind == "callback":
            return self.call(pts, time)
        if self.kind == "nodal":
            return _einsum("qa,fai->fqi", FACE_RULE, self.nodal[faces])
        verts = self.values[faces]                                       # (F, 3, 3)
        if trace == "p1":
            return _einsum("qa,fai->fqi", FACE_RULE, verts)
        ids = np.stack([self.edge_index(faces[:, a], faces[:, b]) for a, b in _FACE_EDGES], axis=1)
        mids = self.values[self.n + ids]
        return _einsum("qa,fai->fqi", _FACE_P2_VERTEX, verts) + _einsum("qe,fei->fqi", _FACE_P2_EDGE, mids)


def estimated_memory(tetrahedra, species):
    """Bytes a solve needs by the fitted per-tetrahedron estimate (see ``_BYTES_PER_TET``)."""
    a, b = _BYTES_PER_TET
    return float(tetrahedra) * (a * species + b * species ** 2)


# ---- linear solves --------------------------------------------------------------------------------------------

def _gmres_tolerance_keyword():
    """SciPy 1.12 renamed GMRES's ``tol`` to ``rtol``; the package supports SciPy from 1.11.2."""
    return "rtol" if "rtol" in inspect.signature(gmres).parameters else "tol"


class _Krylov:
    """GMRES with an incomplete-LU preconditioner, behind the ``solve`` of a factor; ``iterations`` counts the inner
    iterations of every solve."""

    def __init__(self, matrix, fill_factor):
        self.matrix = matrix
        self.ilu = spilu(matrix.tocsc(), drop_tol=ILU_DROP_TOLERANCE, fill_factor=fill_factor)
        self.preconditioner = LinearOperator(matrix.shape, self.ilu.solve)
        self.iterations = 0

    def solve(self, rhs):
        if not np.all(np.isfinite(rhs)):
            raise core.LinearSolveError("GMRES: the right-hand side is not finite (a NaN or inf in a source, a "
                                        "flux, a rate or the state)")
        count = [0]

        def tick(_residual):
            count[0] += 1
        options = {_gmres_tolerance_keyword(): GMRES_TOLERANCE, "atol": 0.0}
        x, info = gmres(self.matrix, rhs, restart=GMRES_RESTART, maxiter=-(-GMRES_MAX_ITERATIONS // GMRES_RESTART),
                        M=self.preconditioner, callback=tick, callback_type="pr_norm", **options)
        self.iterations += count[0]
        if info != 0:
            residual = np.linalg.norm(rhs - self.matrix @ x) / max(np.linalg.norm(rhs), np.finfo(float).tiny)
            raise core.LinearSolveError(f"GMRES did not reach {GMRES_TOLERANCE:g} of the right-hand side in "
                                        f"{GMRES_MAX_ITERATIONS} iterations (relative residual {residual:.3g})")
        return x


# ---- the discrete problem -------------------------------------------------------------------------------------

class _Problem:
    def __init__(self, mesh, species, reactions, advection_velocity, temperature, prescribed_concentration,
                 inward_species_flux, mass_transfer, surface_reactions, species_source_density, stabilization,
                 transient, linear_solver):
        if not isinstance(mesh, Mesh3D):
            raise TypeError("mesh must be a galerkin.mesh3d.Mesh3D (tetrahedra); a 2D mesh goes to "
                            "galerkin.species_transport.solve_species_transport")
        if not species or not all(isinstance(s, core.DilutedSpecies) for s in species):
            raise TypeError("species must be a nonempty sequence of DilutedSpecies")
        self.names = [s.name for s in species]
        if len(set(self.names)) != len(self.names):
            raise ValueError("species names must be distinct")
        if stabilization not in ("none", "supg"):
            raise ValueError('stabilization must be "none" or "supg"')
        if linear_solver not in ("auto", "direct", "gmres"):
            raise ValueError('linear_solver must be "auto", "direct" or "gmres"')
        self.mesh, self.species, self.supg, self.transient = mesh, tuple(species), stabilization == "supg", transient
        self.geo = _Tetrahedra(mesh.nodes, mesh.tets)
        self.N, self.S, self.T = mesh.nodes.shape[0], len(species), len(mesh.tets)
        self.memory_estimate = estimated_memory(self.T, self.S)
        if self.memory_estimate > MAX_ESTIMATED_MEMORY:
            raise ValueError(f"the solve would need about {self.memory_estimate / 1e9:.1f} GB ({self.T} tetrahedra, "
                             f"{self.S} species), above MAX_ESTIMATED_MEMORY = {MAX_ESTIMATED_MEMORY / 1e9:.1f} GB: the "
                             "assembly keeps per-tetrahedron arrays of the whole mesh; use a coarser mesh, or raise "
                             "galerkin.species_transport3d.MAX_ESTIMATED_MEMORY where the memory is there")
        self._refuse_untagged_faces()
        # the path, from the limit as it is when the solve starts
        self.linear_solver = (linear_solver if linear_solver != "auto"
                              else "direct" if self.N * self.S <= MAX_DIRECT_UNKNOWNS else "gmres")
        self.fill_factor = ILU_FILL_FACTOR
        self.newton_tolerance = NEWTON_TOLERANCE
        self.tensor = np.stack([self._diffusivity(s) for s in species])           # (S, T, 3, 3)
        self.K = np.stack([self.geo.stiffness(self.tensor[i]) for i in range(self.S)])  # (S, T, 4, 4)
        self.mass = self.geo.mass()                                               # (T, 4, 4)
        self.temperature_given = temperature is not None
        if temperature is None:
            self.temp_mid = self.temp_nodes = None
        else:
            core.refuse(temperature=temperature)
            t = np.asarray(temperature, dtype=float)
            if t.shape == ():
                t = np.full(self.N, core.real(temperature, "temperature", positive=True))
            if t.shape != (self.N,) or not np.all(np.isfinite(t)) or np.any(t <= 0):
                raise ValueError("temperature must be a positive scalar or a nodal (N,) array in K")
            self.temp_nodes, self.temp_mid = t, self.geo.at_points(t)
        self.reactions = [core.Reaction(r, self.names, self.temperature_given, f"reactions[{k}]")
                          for k, r in enumerate(reactions)]
        self._check_elements()
        core.refuse(advection_velocity=advection_velocity)
        self.velocity = _Velocity(mesh, self.geo, advection_velocity, transient)
        self.face_trace = "p2"
        self.dirichlet = self._dirichlet(prescribed_concentration)
        self.flux = self._per_tag(inward_species_flux, "inward_species_flux", self._flux_value)
        self.transfer = self._per_tag(mass_transfer, "mass_transfer", self._transfer_value)
        self.surface = {}
        if surface_reactions is not None:
            if not isinstance(surface_reactions, Mapping):
                raise ValueError("surface_reactions must be a mapping {tag: [MassActionReaction, ...]}")
            for tag, rxs in surface_reactions.items():
                self._faces(tag, "surface_reactions")
                rxs = [rxs] if isinstance(rxs, core.MassActionReaction) else list(rxs)
                self.surface[tag] = [core.Reaction(r, self.names, self.temperature_given,
                                                   f"surface_reactions[{tag!r}][{k}]") for k, r in enumerate(rxs)]
                for k, rx in enumerate(self.surface[tag]):
                    self._conserves(rx, f"surface_reactions[{tag!r}][{k}]")
                    if rx.enthalpy is not None:
                        raise ValueError(f"surface_reactions[{tag!r}][{k}]: reaction_enthalpy is taken on volume "
                                         "reactions only (the heat source density); a surface reaction's heat would "
                                         "be a boundary heat flux, which this solver does not report")
        self.source = self._source(species_source_density)
        self.face_geometry = {}
        self._refuse_doubled_faces()
        self.fixed = np.zeros(self.N * self.S, dtype=bool)
        self.fixed_values = np.zeros(self.N * self.S)
        for (i, tag), (nodes, values) in self.dirichlet.items():
            self.fixed[i * self.N + nodes] = True
            self.fixed_values[i * self.N + nodes] = values
        self.free = np.flatnonzero(~self.fixed)
        self._pattern()

    # -- inputs
    def _diffusivity(self, s):
        core.refuse(diffusion_coefficient=s.diffusion_coefficient)
        value = s.diffusion_coefficient
        if isinstance(value, Mapping):
            names = list(self.mesh.region_names or [])
            regions = np.asarray(self.mesh.regions) if self.mesh.regions is not None else None
            if regions is None:
                raise ValueError(f"{s.name}: a per-region diffusion_coefficient needs mesh regions")
            missing = set(names[r] for r in np.unique(regions)) - set(value)
            if missing or set(value) - set(names):
                raise ValueError(f"{s.name}: diffusion_coefficient regions {sorted(value)} do not match the mesh "
                                 f"regions {sorted(names)}")
            table = {n: _tensor(v, f"{s.name}: diffusion_coefficient[{n!r}]") for n, v in value.items()}
            return np.stack([table[names[r]] for r in regions])
        return np.broadcast_to(_tensor(value, f"{s.name}: diffusion_coefficient"), (self.T, 3, 3)).copy()

    def _check_elements(self):
        comps = [s.elements for s in self.species]
        if all(c is None for c in comps):
            self.element_names, self.composition = [], np.zeros((self.S, 0))
            return
        if any(c is None for c in comps):
            raise ValueError("elements: give a composition for every species or for none")
        self.element_names = sorted({e for c in comps for e in c})
        self.composition = np.array([[core.real(c.get(e, 0), f"elements of {s.name}", nonnegative=True)
                                      for e in self.element_names] for s, c in zip(self.species, comps)])
        for k, rx in enumerate(self.reactions):
            self._conserves(rx, f"reactions[{k}]")

    def _conserves(self, rx, label):
        """With element compositions given, a volume or surface reaction must conserve every element."""
        if not self.element_names:
            return
        imbalance = rx.nu @ self.composition
        if np.any(np.abs(imbalance) > 1e-12 * max(1.0, np.abs(self.composition).max())):
            raise ValueError(f"{label} does not conserve the elements: "
                             + ", ".join(f"{e} {v:+g}" for e, v in zip(self.element_names, imbalance) if v))

    def _faces(self, tag, what):
        faces = (self.mesh.tagged_faces or {}).get(tag)
        if faces is None or len(faces) == 0:
            raise ValueError(f"{what}: the mesh has no boundary faces tagged {tag!r}")
        return np.asarray(faces, dtype=np.int64).reshape(-1, 3)

    def species_map(self, value, what):
        if not isinstance(value, Mapping):
            raise ValueError(f"{what} must be a mapping {{species: value}}")
        for name in value:
            if name not in self.names:
                raise ValueError(f"{what} names {name!r}, which is not a species of the system")
        return value

    def _dirichlet(self, given):
        out = {}
        if given is None:
            return out
        core.refuse(prescribed_concentration=given)
        if not isinstance(given, Mapping):
            raise ValueError("prescribed_concentration must be a mapping {tag: {species: value}}")
        for tag, per in given.items():
            nodes = np.unique(self._faces(tag, "prescribed_concentration"))
            for name, v in self.species_map(per, f"prescribed_concentration[{tag!r}]").items():
                i = self.names.index(name)
                if callable(v):
                    values = np.asarray(v(self.mesh.nodes[nodes]), dtype=float)
                else:
                    values = np.full(nodes.size, core.real(v, f"prescribed_concentration[{tag!r}][{name!r}]"))
                if values.shape != (nodes.size,) or not np.all(np.isfinite(values)):
                    raise ValueError(f"prescribed_concentration[{tag!r}][{name!r}] must give finite values")
                out[(i, tag)] = (nodes, values)
        return out

    def _flux_value(self, v, label):
        if callable(v):
            return v
        return core.real(v, label)

    def _transfer_value(self, v, label):
        if not isinstance(v, core.MassTransfer):
            raise TypeError(f"{label} must be a MassTransfer record")
        core.refuse(mass_transfer_coefficient=v.mass_transfer_coefficient, bulk_concentration=v.bulk_concentration)
        return (core.real(v.mass_transfer_coefficient, f"{label}.mass_transfer_coefficient", nonnegative=True),
                core.real(v.bulk_concentration, f"{label}.bulk_concentration"))

    def _per_tag(self, given, what, convert):
        out = {}
        if given is None:
            return out
        core.refuse(**{what: given})
        if not isinstance(given, Mapping):
            raise ValueError(f"{what} must be a mapping {{tag: {{species: value}}}}")
        for tag, per in given.items():
            self._faces(tag, what)
            for name, v in self.species_map(per, f"{what}[{tag!r}]").items():
                out[(self.names.index(name), tag)] = convert(v, f"{what}[{tag!r}][{name!r}]")
        return out

    def _source(self, given):
        out = {}
        if given is None:
            return out
        core.refuse(species_source_density=given)
        for name, v in self.species_map(given, "species_source_density").items():
            out[self.names.index(name)] = v if callable(v) else core.real(v, f"species_source_density[{name!r}]")
        return out

    # -- faces
    def _face_geo(self, tag):
        if tag not in self.face_geometry:
            self.face_geometry[tag] = self._geometry(self._faces(tag, "boundary"))
        return self.face_geometry[tag]

    def own_face_geo(self, tag):
        """The geometry of the faces ``tag`` owns (``tags``): each boundary face is counted once."""
        self.tags()
        return self._own_geometry[tag]

    def _face_key(self, faces):
        return _keys(np.sort(np.asarray(faces, dtype=np.int64), axis=1), self.N)

    def _refuse_untagged_faces(self):
        """Every exterior face must carry a tag of ``mesh.tagged_faces`` (one or, in a table built without
        ``Mesh3D.check``, more), and every tagged face must be an exterior face: the advective inflows, the
        integration-by-parts balance and the inflow warning read the boundary by tag, so an untagged face would drop
        out of them without a word (review, 2026-12-23)."""
        local = np.sort(self.geo.tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
        keys, counts = np.unique(_keys(local, self.N), return_counts=True)
        exterior = keys[counts == 1]
        tables = [np.asarray(f, dtype=np.int64).reshape(-1, 3) for f in (self.mesh.tagged_faces or {}).values()]
        tagged = np.unique(np.concatenate([self._face_key(f) for f in tables])) if tables else np.zeros(0, np.int64)
        untagged = int(np.count_nonzero(~np.isin(exterior, tagged)))
        if untagged:
            raise ValueError(f"mesh: {untagged} of its {exterior.size} exterior faces carry no tag of "
                             "mesh.tagged_faces; tag every exterior face (the advective balance and the inflow warning "
                             "read the boundary by tag), for example with galerkin.mesh3d.tag_faces_by_node_sets")
        inner = int(np.count_nonzero(~np.isin(tagged, exterior)))
        if inner:
            raise ValueError(f"mesh: {inner} tagged faces are not exterior faces of its tetrahedra")

    def _owner_centroids(self, faces):
        """The centroid of the tetrahedron that holds each face."""
        return self.geo.centroids[self.owners(faces)]

    def owners(self, faces):
        """The tetrahedron that holds each face."""
        if not hasattr(self, "_tet_face_keys"):
            local = np.sort(self.geo.tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
            keys = _keys(local, self.N)
            self._tet_face_order = np.argsort(keys, kind="stable")
            self._tet_face_keys = keys[self._tet_face_order]
        key = self._face_key(faces)
        where = np.minimum(np.searchsorted(self._tet_face_keys, key), len(self._tet_face_keys) - 1)
        if not np.array_equal(self._tet_face_keys[where], key):
            raise ValueError("a tagged face is not a face of the mesh's tetrahedra")
        return self._tet_face_order[where] // 4

    def _geometry(self, faces):
        p = self.mesh.nodes[faces]                                        # (F, 3, 3)
        cross = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        double = np.linalg.norm(cross, axis=1)
        normal = cross / double[:, None]
        # outward: away from the tetrahedron that holds the face
        flip = _einsum("fi,fi->f", normal, p.mean(axis=1) - self._owner_centroids(faces)) < 0
        normal[flip] *= -1
        points = _einsum("qa,fai->fqi", FACE_RULE, p)
        weights = 0.5 * double[:, None] * FACE_WEIGHTS[None, :]
        return (faces, points, FACE_RULE, weights, normal)

    def tags(self):
        """The face tags in the order they claim faces, each with the faces no earlier tag holds (a tag whose faces
        all belong to earlier ones is left out): the tags with a condition or a surface reaction first (sorted), then
        the others, fewer faces first. Advective inflows and the inflow warning count each face once."""
        if not hasattr(self, "_own_geometry"):
            given = {tag for (_i, tag) in (*self.dirichlet, *self.flux, *self.transfer)} | set(self.surface)
            every = sorted(t for t, f in (self.mesh.tagged_faces or {}).items() if len(f))
            claimed, order, self._own_geometry = np.zeros(0, dtype=np.int64), [], {}
            rest = sorted((t for t in every if t not in given), key=lambda t: (len(self._faces(t, "boundary")), t))
            for tag in [t for t in every if t in given] + rest:
                faces = self._faces(tag, "boundary")
                keys = self._face_key(faces)
                keep = ~np.isin(keys, claimed)
                claimed = np.union1d(claimed, keys)
                if keep.any():
                    order.append(tag)
                    self._own_geometry[tag] = self._face_geo(tag) if keep.all() else self._geometry(faces[keep])
            self._tag_order = sorted(order)
        return self._tag_order

    def _refuse_doubled_faces(self):
        """Two tags that share mesh faces may not both carry a condition for the same species, nor both a surface
        reaction: the condition would act twice on those faces (``Mesh3D.check`` allows one tag per exterior face;
        a tag table built without it may overlap)."""
        def keys(tag):
            return self._face_key(self._faces(tag, "boundary"))
        labels = {"dirichlet": "prescribed_concentration", "flux": "inward_species_flux", "transfer": "mass_transfer"}
        for i, name in enumerate(self.names):
            held = [(labels[k], tag) for k in ("dirichlet", "flux", "transfer") for (j, tag) in getattr(self, k)
                    if j == i]
            for x, (ka, ta) in enumerate(held):
                for kb, tb in held[x + 1:]:
                    if ta != tb and np.intersect1d(keys(ta), keys(tb)).size:
                        raise ValueError(f"{ka}[{ta!r}] and {kb}[{tb!r}] give species {name!r} a condition on the "
                                         "same mesh faces; give that boundary one condition")
        tags = sorted(self.surface)
        for x, ta in enumerate(tags):
            for tb in tags[x + 1:]:
                if np.intersect1d(keys(ta), keys(tb)).size:
                    raise ValueError(f"surface_reactions[{ta!r}] and surface_reactions[{tb!r}] share mesh faces; give "
                                     "those faces their reactions once")

    def boundary_velocity(self, faces, pts, time):
        return self.velocity.on_faces(faces, pts, time, self.face_trace)

    def element_peclet(self, time):
        """The cell Peclet number u_K h_K / (2 D_u) of every species and tetrahedron (S, T), as SUPG's tau has it."""
        _, ucen, _ = self.velocity.at(time)
        speed = np.linalg.norm(ucen, axis=1)
        length = p1.streamline_length(self.geo.gradients, ucen)
        with np.errstate(invalid="ignore", divide="ignore"):
            unit = np.where(speed[:, None] > 0, ucen / np.where(speed > 0, speed, 1.0)[:, None], 0.0)
        out = np.zeros((self.S, self.T))
        for i in range(self.S):
            du = np.where(speed > 0, _einsum("ti,tij,tj->t", unit, self.tensor[i], unit), self.tensor[i][:, 0, 0])
            out[i] = p1.supg_tau(speed, length, du, 0.0)[1]
        return out

    def inflow_flux_peclet(self, time):
        """``{tag: {species: largest cell Peclet number}}`` of the tetrahedra on the faces of ``natural_inflow`` where
        the velocity enters, for the species without an inlet value there."""
        missing = self.natural_inflow(time)
        if not missing:
            return {}
        pe = self.element_peclet(time)
        top = 0.0
        speeds = {}
        for tag in missing:
            faces, pts, _shape, _wq, normal = self.own_face_geo(tag)
            u = self.boundary_velocity(faces, pts, time)
            speeds[tag] = (faces, _einsum("fqi,fi->fq", u, normal))
            top = max(top, float(np.abs(u).max(initial=0.0)))
        out = {}
        for tag, names in missing.items():
            faces, un = speeds[tag]
            entering = np.any(un < -1e-12 * top, axis=1)
            owners = self.owners(faces[entering])
            out[tag] = {n: float(pe[self.names.index(n), owners].max(initial=0.0)) for n in names}
        return out

    def natural_inflow(self, time):
        """``{tag: [species]}`` of the tagged faces where the velocity enters (u . n < 0 at a face quadrature point,
        beyond 1e-12 of the largest boundary speed) and a species has neither a prescribed concentration nor a mass
        transfer there."""
        if self.velocity.kind == "none":
            return {}
        speeds = {}
        for tag in self.tags():
            faces, pts, _shape, _wq, normal = self.own_face_geo(tag)
            u = self.boundary_velocity(faces, pts, time)
            speeds[tag] = (_einsum("fqi,fi->fq", u, normal), np.abs(u).max(initial=0.0))
        top = max((v[1] for v in speeds.values()), default=0.0)
        out = {}
        for tag, (un, _) in speeds.items():
            if top > 0 and np.any(un < -1e-12 * top):
                missing = [n for i, n in enumerate(self.names) if (i, tag) not in self.dirichlet
                           and (i, tag) not in self.transfer]
                if missing:
                    out[tag] = missing
        return out

    # -- assembly pattern and linear solves
    def _pattern(self):
        """The CSR structure of the element blocks and each element entry's position in it (``slots``, int32 while
        the pattern fits), built in blocks of tetrahedra so that no (T, 16 S^2) int64 array is held."""
        t = self.geo.tets
        S, N = self.S, self.N
        idx = (np.arange(S)[None, :, None] * N + t[:, None, :]).reshape(len(t), 4 * S)   # (T, 4S) species-major
        self.elem_dofs = idx
        n = S * N
        small = np.int32 if n < 2 ** 31 else np.int64
        rows = np.repeat(idx.astype(small), 4 * S, axis=1).ravel()
        cols = np.tile(idx.astype(small), (1, 4 * S)).ravel()
        structure = sp.csr_matrix((np.ones(rows.size, dtype=np.float32), (rows, cols)), shape=(n, n))
        del rows, cols
        structure.sum_duplicates()
        structure.sort_indices()
        self.indices = structure.indices.astype(small)
        self.indptr = structure.indptr.astype(np.int64)
        self.pattern_keys = np.repeat(np.arange(n, dtype=np.int64), np.diff(self.indptr)) * n + self.indices
        del structure
        position = small if self.pattern_keys.size < 2 ** 31 else np.int64
        chunk = max(1, (1 << 22) // (16 * S * S))
        self.slots = np.empty(len(t) * 16 * S * S, dtype=position)
        for start in range(0, len(t), chunk):
            block = idx[start:start + chunk].astype(np.int64)
            key = (np.repeat(block, 4 * S, axis=1) * n + np.tile(block, (1, 4 * S))).ravel()
            self.slots[start * 16 * S * S:(start + len(block)) * 16 * S * S] = np.searchsorted(self.pattern_keys, key)

    def slots_of(self, rows, cols):
        """The positions in the pattern of entries (rows, cols) (every boundary block lies in it)."""
        key = rows.astype(np.int64) * (self.S * self.N) + cols
        return np.searchsorted(self.pattern_keys, key)

    def matrix(self, slots, data):
        n = self.S * self.N
        values = np.bincount(np.concatenate(slots), weights=np.concatenate(data), minlength=len(self.pattern_keys))
        return sp.csr_matrix((values, self.indices, self.indptr), shape=(n, n))

    def factor(self, matrix):
        """SuperLU factors, or GMRES with an ILU, of a free-dof matrix (CSC). The last one is kept with a copy of its
        matrix and reused when the next matrix is exactly equal."""
        last = getattr(self, "_last_factor", None)
        if (last is not None and last[0].shape == matrix.shape and np.array_equal(last[0].indptr, matrix.indptr)
                and np.array_equal(last[0].indices, matrix.indices) and np.array_equal(last[0].data, matrix.data)):
            return last[1]
        # a factorization that fails is the engine's error, named by the step that needed it: Newton and the step
        # estimate turn LinearSolveError into SpeciesTransportConvergenceError (review, 2026-12-23: SuperLU's and
        # spilu's RuntimeError read as a singular Jacobian in Newton and escaped the step estimate unconverted)
        try:
            if self.linear_solver == "direct":
                solver = splu(matrix, permc_spec=core.ORDERING)
            else:
                solver = _Krylov(matrix.tocsr(), self.fill_factor)
        except RuntimeError as error:
            name = "the sparse LU" if self.linear_solver == "direct" else "the incomplete LU of GMRES"
            raise core.LinearSolveError(f"{name} failed: the matrix is singular to working precision ({error})") \
                from None
        self._last_factor = (matrix.copy(), solver)
        return solver

    def _advection_operators(self, time, umid, w):
        """``int (u.grad phi_b) phi_a`` per element (T, 4, 4) and ``u.grad phi_b`` at the points (T, q, b)."""
        key = float(time)
        cache = self.__dict__.setdefault("_advection_cache", {})
        if key not in cache:
            ug_op = _einsum("tqi,tbi->tqb", umid, self.geo.gradients)                  # (T, q, b)
            adv_op = np.matmul(RULE.T, w[:, :, None] * ug_op)                          # (T, a, b)
            if len(cache) >= 4:
                cache.pop(next(iter(cache)))
            cache[key] = (adv_op, ug_op)
        return cache[key]

    def _scatter(self, Fv, dofs, values):
        Fv += np.bincount(dofs.ravel(), weights=values.ravel(), minlength=Fv.size)

    # -- the residual
    def residual(self, c, time, tau=None, want_jacobian=True, parts=False):
        """Spatial residual ``F(c)`` (all dofs, Dirichlet rows unchanged) and its Jacobian; with ``parts``, the
        all-node integrals of each term for the balance."""
        S, N, T, geo = self.S, self.N, self.T, self.geo
        C = c.reshape(S, N)
        ce = C[:, geo.tets]                                              # (S, T, 4)
        cq = _einsum("qa,sta->stq", RULE, ce)                            # (S, T, q)
        w = np.repeat((geo.volume / 4.0)[:, None], 4, axis=1)            # (T, q) weights
        umid, ucen, udiv = self.velocity.at(time, divergence=parts)
        gradc = _einsum("tai,sta->sti", geo.gradients, ce)               # (S, T, 3)
        F = _einsum("stab,stb->sta", self.K, ce)                         # diffusion
        ugrad = _einsum("tqi,sti->stq", umid, gradc)                     # (S, T, q)
        F += (w * ugrad) @ RULE                                          # advection, tested with phi_a
        adv_op, ug_op = self._advection_operators(time, umid, w)
        temp = self.temp_mid
        R = np.zeros((S, T, 4))
        dR = np.zeros((S, S, T, 4))
        if self.reactions:
            r, dr = core.rates(self.reactions, cq, temp)
            nu = np.stack([rx.nu for rx in self.reactions])               # (J, S)
            R = _einsum("js,jtq->stq", nu, r)
            dR = _einsum("js,jktq->sktq", nu, dr)
        src = np.zeros((S, T, 4))
        for i, v in self.source.items():
            src[i] = (np.asarray(v(geo.points, time), dtype=float).reshape(T, 4) if callable(v)
                      else np.full((T, 4), v))
        F -= (w * (R + src)) @ RULE
        Je = None
        if want_jacobian:
            Je = np.zeros((T, S, 4, S, 4))
            for i in range(S):
                Je[:, i, :, i, :] += self.K[i] + adv_op
            Je -= ((dR * w) @ _PHI_PHI).reshape(S, S, T, 4, 4).transpose(2, 0, 3, 1, 4)
        # SUPG: tau (u_K . grad phi_a) [u . grad c - R - s]; the time term is in the mass matrix
        if self.supg and tau is not None:
            tau, wa = self.supg_weight(tau, ucen)                        # wa (T, 4): u_K . grad phi_a
            resid = ugrad - R - src                                      # (S, T, q)
            F += tau[:, :, None] * wa[None] * (w * resid).sum(-1)[..., None]
            if want_jacobian:
                wug = (w[:, :, None] * ug_op).sum(1)                       # (T, b)
                for i in range(S):
                    Je[:, i, :, i, :] += tau[i][:, None, None] * wa[:, :, None] * wug[:, None, :]
                G = (dR * w) @ RULE                                        # (S, S, T, b)
                Je -= (tau[:, None, :, None, None] * wa[None, None, :, :, None]
                       * G[:, :, :, None, :]).transpose(2, 0, 3, 1, 4)
        Fv = np.zeros(S * N)
        self._scatter(Fv, self.elem_dofs, F.transpose(1, 0, 2).reshape(T, 4 * S))
        slots = [self.slots] if want_jacobian else []
        datas = [Je.reshape(-1)] if want_jacobian else []
        bparts = {}
        # boundary conditions (diffusive inward fluxes), subtracted from the residual
        for (i, tag), v in self.flux.items():
            faces, pts, shape, wq, _ = self._face_geo(tag)
            q = np.asarray(v(pts, time), dtype=float) if callable(v) else np.full(pts.shape[:2], v)
            load = _einsum("fq,qa,fq->fa", wq, shape, q)
            self._scatter(Fv, i * N + faces, -load)
            bparts[("flux", i, tag)] = float(load.sum())
        for (i, tag), (km, cb) in self.transfer.items():
            faces, pts, shape, wq, _ = self._face_geo(tag)
            cqf = _einsum("qa,fa->fq", shape, C[i][faces])
            q = km * (cb - cqf)
            load = _einsum("fq,qa,fq->fa", wq, shape, q)
            self._scatter(Fv, i * N + faces, -load)
            bparts[("transfer", i, tag)] = float(load.sum())
            if want_jacobian:
                block = km * _einsum("fq,qa,qb->fab", wq, shape, shape)
                d = i * N + faces
                slots.append(self.slots_of(np.repeat(d, 3, axis=1).ravel(), np.tile(d, (1, 3)).ravel()))
                datas.append(block.ravel())
        for tag, rxs in self.surface.items():
            faces, pts, shape, wq, _ = self._face_geo(tag)
            cqf = _einsum("qa,sfa->sfq", shape, C[:, faces])             # (S, F, q)
            tq = None if self.temp_nodes is None else _einsum("qa,fa->fq", shape, self.temp_nodes[faces])
            r, dr = core.rates(rxs, cqf, tq)
            nu = np.stack([rx.nu for rx in rxs])
            flux = _einsum("js,jfq->sfq", nu, r)                         # inward production per area
            dflux = _einsum("js,jkfq->skfq", nu, dr)
            for i in range(S):
                load = _einsum("fq,qa,fq->fa", wq, shape, flux[i])
                self._scatter(Fv, i * N + faces, -load)
                bparts[("surface", i, tag)] = bparts.get(("surface", i, tag), 0.0) + float(load.sum())
            if want_jacobian:
                blk = -_einsum("fq,qa,qb,skfq->fskab", wq, shape, shape, dflux)   # (F, S, S, 3, 3)
                for i in range(S):
                    for k in range(S):
                        di, dk = i * N + faces, k * N + faces
                        slots.append(self.slots_of(np.repeat(di, 3, axis=1).ravel(), np.tile(dk, (1, 3)).ravel()))
                        datas.append(blk[:, i, k].ravel())
        J = self.matrix(slots, datas) if want_jacobian else None
        if not parts:
            return Fv, J
        integrals = {"production": _einsum("tq,stq->s", w, R), "source": _einsum("tq,stq->s", w, src),
                     "assembled_advection": _einsum("tq,stq->s", w, ugrad),
                     "divergence_term": _einsum("tq,stq,tq->s", w, cq, udiv),
                     "boundary": bparts, "advective_inflow": self._advective_inflow(C, time)}
        return Fv, J, integrals

    def _advective_inflow(self, C, time):
        out = {}
        for tag in self.tags():
            faces, pts, shape, wq, normal = self.own_face_geo(tag)
            un = _einsum("fqi,fi->fq", self.boundary_velocity(faces, pts, time), normal)
            cqf = _einsum("qa,sfa->sfq", shape, C[:, faces])
            out[tag] = -_einsum("fq,sfq,fq->s", wq, cqf, un)
        return out

    # -- SUPG and the mass matrix
    def supg_tau(self, c, time):
        """Per species and element (S, T); and the largest cell Peclet number."""
        geo = self.geo
        _, ucen, _ = self.velocity.at(time)
        speed = np.linalg.norm(ucen, axis=1)
        length = p1.streamline_length(geo.gradients, ucen)
        with np.errstate(invalid="ignore", divide="ignore"):
            unit = np.where(speed[:, None] > 0, ucen / np.where(speed > 0, speed, 1.0)[:, None], 0.0)
        tau = np.zeros((self.S, self.T))
        pe_max = 0.0
        sigma = np.zeros((self.S, self.T))
        if self.reactions:
            C = c.reshape(self.S, self.N)
            cc = C[:, geo.tets].mean(axis=2)                              # centroid states (S, T)
            tc = None if self.temp_nodes is None else self.temp_nodes[geo.tets].mean(axis=1)
            _, dr = core.rates(self.reactions, cc, tc)
            nu = np.stack([rx.nu for rx in self.reactions])
            dR = _einsum("js,jkt->skt", nu, dr)
            sigma = np.abs(np.stack([dR[i, i] for i in range(self.S)]))
        for i in range(self.S):
            du = _einsum("ti,tij,tj->t", unit, self.tensor[i], unit)
            du = np.where(speed > 0, du, self.tensor[i][:, 0, 0])
            tau[i], pe = p1.supg_tau(speed, length, du, sigma[i])
            pe_max = max(pe_max, float(pe.max(initial=0.0)))
        return tau, pe_max

    def supg_weight(self, tau, ucen):
        """``(tau, u_K . grad phi_a)`` of the SUPG test function, or a step's frozen pair (``frozen_supg``)."""
        if isinstance(tau, tuple):
            return tau
        return tau, _einsum("tai,ti->ta", self.geo.gradients, ucen)

    def frozen_supg(self, c, time):
        """The SUPG weight of a step: tau and the weighting velocity together, from the state ``c`` and the velocity
        at ``time`` (the step's start state and its middle time), as in the 2D engine."""
        tau = self.supg_tau(c, time)[0]
        _, ucen, _ = self.velocity.at(time)
        return (tau, _einsum("tai,ti->ta", self.geo.gradients, ucen))

    def supg_mass(self, tau, time):
        """``int tau (u_K . grad phi_a) phi_b``: (S, T, 4, 4), int phi_b = V/4."""
        _, ucen, _ = self.velocity.at(time)
        tau, wa = self.supg_weight(tau, ucen)
        return _einsum("st,ta,t->sta", tau, wa, self.geo.volume / 4.0)[:, :, :, None] * np.ones((1, 1, 1, 4))

    def mass_matrix(self, tau, time):
        """The time-derivative matrix: consistent mass, plus the SUPG mass when stabilized."""
        S, T = self.S, self.T
        blocks = np.zeros((T, S, 4, S, 4))
        for i in range(S):
            blocks[:, i, :, i, :] = self.mass
            if self.supg and tau is not None:
                blocks[:, i, :, i, :] += self.supg_mass(tau, time)[i]
        return self.matrix([self.slots], [blocks.reshape(-1)])

    # -- what the shared balances, steady start and time loop read
    def integral(self, c):
        """``int c_i dV`` per species."""
        C = c.reshape(self.S, self.N)
        return _einsum("t,sta->s", self.geo.volume / 4.0, C[:, self.geo.tets])

    def length(self):
        """The cube root of the domain's volume."""
        return float(np.cbrt(np.sum(self.geo.volume)))

    def closure_floor(self, value):
        """The smallest balance scale of a steady solve whose largest datum is ``value``: D c l (mol/s), D the
        largest diffusivity and l the cube root of the volume."""
        return float(np.max(np.abs(self.tensor))) * value * self.length()

    # -- the 2D engine's refinements (core.Refinements), on tetrahedra
    def time_probe(self, concentration_tolerance=1e-12, fixed=False, origin=0.0):
        """The time-data probe of a transient run, as the 2D engine's: the callables of time among the data, each
        reduced to its values at its own points (sources and a velocity callback at the volume rule's points, fluxes
        at the face rule's points), all rate data. Numbers, arrays, a flow result and the prescribed concentrations
        (callbacks of the nodes only) do not depend on time and are not probed.

        A source or velocity is judged per mesh region (its points grouped by the region of their tetrahedron; one
        group without regions), a flux per tag. A source's tolerance is ``concentration_tolerance`` (mol/m^3 over a
        step), a flux's that divided by the largest ``4 a / (3 V)`` of its faces (a the face's area, V the volume of
        its tetrahedron: a third of the face to each of its corners, whose lumped share is V / 4); a velocity has
        none. ``origin``: the time the solver counts its steps from."""
        data, groups, tolerance = {}, {}, {}
        points = self.geo.points
        regions = None if self.mesh.regions is None else np.asarray(self.mesh.regions, dtype=int)
        for i, v in sorted(self.source.items()):
            if callable(v):
                name = f"species_source_density[{self.names[i]!r}]"
                data[name] = (_time_data.RATE, lambda t, v=v: v(points, t))
                tolerance[name] = concentration_tolerance
                if regions is not None:
                    groups[name] = regions[:, None]
        for (i, tag), v in self.flux.items():
            if callable(v):
                faces, pts, _shape, weights, _normal = self._face_geo(tag)
                name = f"inward_species_flux[{tag!r}][{self.names[i]!r}]"
                data[name] = (_time_data.RATE, lambda t, v=v, pts=pts: v(pts, t))
                area = np.sum(weights, axis=1)
                volume = self.geo.volume[self.owners(faces)]
                tolerance[name] = concentration_tolerance / float(np.max(4.0 * area / (3.0 * volume)))
        if self.velocity.kind == "callback":
            data["advection_velocity"] = (_time_data.RATE, lambda t: self.velocity.call(points, t))
            if regions is not None:
                groups["advection_velocity"] = regions[:, None, None]
        return _time_data.DataProbe(data, groups=groups, tolerance=tolerance, fixed=fixed, origin=origin)

    def node_shares(self):
        """Each node's share of the volume, a quarter of each tetrahedron it is a corner of (the first-instant
        inflow)."""
        return np.bincount(self.geo.tets.ravel(), np.repeat(self.geo.volume / 4.0, 4), self.N)

    def source_points(self):
        """The volume rule's points, where the well-mixed start averages a source callback."""
        return self.geo.points

    def negative_point(self, c, time, i, node):
        """Where species ``i`` is at its minimum, for ``NegativeConcentrationWarning``: the node's ``position`` (m),
        the largest cell Peclet number of the tetrahedra at it (``element_peclet``, at ``time``), the smallest
        ``diffusivity`` there (the mean of the tensor's diagonal) and the ``length`` h, the longest edge there."""
        at = np.flatnonzero(np.any(self.geo.tets == node, axis=1))
        pe = self.element_peclet(time)[i][at] if self.velocity.kind != "none" else np.zeros(len(at))
        nodes = np.asarray(self.mesh.nodes, dtype=float)
        corners = nodes[self.geo.tets[at]]                                        # (k, 4, 3)
        pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        edges = np.stack([np.linalg.norm(corners[:, a] - corners[:, b], axis=1) for a, b in pairs], axis=1)
        diagonal = np.einsum("tii->t", self.tensor[i][at]) / 3.0
        return {"position": tuple(float(x) for x in nodes[node]), "peclet": float(np.max(pe, initial=0.0)),
                "diffusivity": float(diagonal.min()), "length": float(edges.max())}

    def given_maximum(self, i, initial):
        """The largest value given for species ``i``: its prescribed concentrations and, in a transient run, its
        ``initial`` state (an ``(S N,)`` array); None when nothing is given."""
        values = [float(np.max(v)) for (j, _tag), (_n, v) in self.dirichlet.items() if j == i and np.size(v)]
        if initial is not None:
            values.append(float(np.max(np.asarray(initial).reshape(self.S, self.N)[i])))
        return max(values) if values else None


# ---- results --------------------------------------------------------------------------------------------------

def _state(problem, c, balance, iterations, relative, pe_max, time):
    """One state result; ``time`` (s), which the shared loop passes, is not recorded by the 3D state."""
    S, N = problem.S, problem.N
    C = c.reshape(S, N)
    concentration = {n: C[i].copy() for i, n in enumerate(problem.names)}
    rates = np.zeros((len(problem.reactions), N))
    heat = None
    if problem.reactions:
        rates, _ = core.rates(problem.reactions, C, problem.temp_nodes)
        if any(rx.enthalpy is not None for rx in problem.reactions):
            heat = -sum((rx.enthalpy or 0.0) * rates[j] for j, rx in enumerate(problem.reactions))
    return SpeciesTransport3DResult(
        species=tuple(problem.names), concentration=MappingProxyType(concentration), reaction_rate=rates,
        reaction_heat_source_density=heat, balance=MappingProxyType(balance),
        minimum_concentration={n: float(C[i].min()) for i, n in enumerate(problem.names)},
        negative_node_count={n: int((C[i] < 0).sum()) for i, n in enumerate(problem.names)},
        maximum_cell_peclet_number=pe_max, iteration_count=iterations, relative_residual=relative,
        linear_solver=problem.linear_solver)


# ---- public API -----------------------------------------------------------------------------------------------

def solve_species_transport_3d(mesh, *, species, reactions=(), advection_velocity=None, temperature=None,
                               prescribed_concentration=None, inward_species_flux=None, mass_transfer=None,
                               surface_reactions=None, species_source_density=None, initial_concentration=None,
                               time=None, time_stepping="adaptive", relative_tolerance=None,
                               concentration_tolerance=None, stabilization="none", linear_solver="auto",
                               time_step_limit=None, breakpoint_times=None):
    """Steady (``time=None``) or transient transport of diluted species with reactions on a ``Mesh3D``; see the
    module.

    ``species`` are ``galerkin.species_transport.DilutedSpecies`` (``diffusion_coefficient`` a scalar, a symmetric
    positive-definite 3x3 tensor or ``{region: value}``), ``reactions`` ``MassActionReaction`` records.
    ``advection_velocity`` (m/s) is None, a 3-vector, a nodal ``(N, 3)`` array, a callback ``(x, y, z)`` (steady) or
    ``(x, y, z, t)`` (transient) returning ``(..., 3)``, or a ``Stokes3DResult`` / ``NavierStokes3DResult`` on the
    same mesh. ``prescribed_concentration``, ``inward_species_flux`` (mol/(m^2 s), diffusive, positive inward) and
    ``mass_transfer`` (``MassTransfer`` records) are ``{face tag: {species: value}}``; ``surface_reactions`` is
    ``{face tag: [MassActionReaction]}``; ``species_source_density`` is ``{species: value or callback(points,
    time)}``. A transient run takes ``time`` (s), the output times starting at the initial state's time, and
    ``initial_concentration`` ``{species: value, (N,) array or callback(nodes)}``; ``time_stepping``,
    ``relative_tolerance`` and ``concentration_tolerance`` are those of ``solve_species_transport``, as are
    ``time_step_limit`` (s; an adaptive step is at most this, by default ``MAX_STEP_SHARE`` of its output interval;
    a fixed run splits each interval into equal steps of at most this) and ``breakpoint_times`` (s; no step crosses
    them: give the switching times of time data here).
    ``linear_solver`` is ``"auto"``, ``"direct"`` or ``"gmres"``.
    """
    core.refuse(time=time, relative_tolerance=relative_tolerance, concentration_tolerance=concentration_tolerance,
                time_step_limit=time_step_limit, breakpoint_times=breakpoint_times)
    problem = _Problem(mesh, list(species), list(reactions), advection_velocity, temperature, prescribed_concentration,
                      inward_species_flux, mass_transfer, surface_reactions, species_source_density, stabilization,
                      time is not None, linear_solver)
    start = 0.0 if time is None else float(np.asarray(time, dtype=float).ravel()[0])
    above = {tag: {n: v for n, v in per.items() if v > INFLOW_FLUX_PECLET_LIMIT}
             for tag, per in problem.inflow_flux_peclet(start).items()}
    above = {tag: per for tag, per in above.items() if per}
    if above:
        warnings.warn("cell Peclet numbers above " + f"{INFLOW_FLUX_PECLET_LIMIT:g}" + " on inflow faces without an inlet "
                      "value: " + "; ".join(f"{tag!r} (" + ", ".join(f"{n} {v:.3g}" for n, v in sorted(per.items())) + ")"
                                            for tag, per in sorted(above.items()))
                      + ". A diffusive flux, or none, at an inflow face is not coercive in the advective form; the "
                        "solution can be wrong by its own size. Prescribe the concentration there, or a mass transfer "
                        "with k_m = u.n", InflowFluxPecletWarning, stacklevel=2)
    return core.solve(problem, time=time, time_stepping=time_stepping, relative_tolerance=relative_tolerance,
                      concentration_tolerance=concentration_tolerance, initial_concentration=initial_concentration,
                      state=_state, transient_result=TransientSpeciesTransport3DResult,
                      levels=core.undetermined_levels, stacklevel=2, closure_limit=STEADY_CLOSURE_LIMIT,
                      refinements=core.Refinements(time_step_limit=time_step_limit, breakpoint_times=breakpoint_times,
                                                   max_step_share=MAX_STEP_SHARE,
                                                   negative_tolerance=NEGATIVE_CONCENTRATION_TOLERANCE))
