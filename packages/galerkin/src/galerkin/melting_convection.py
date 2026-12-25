# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D melting and freezing with natural convection in the melt, by the enthalpy–porosity method, SI.

Explicit submodule only. See docs/packages/galerkin/melting_convection.md.

One melting material fills the whole mesh, with no slip (u = 0) on all of its boundary. Per metre of depth,

    rho du/dt + rho (u . grad) u - div(2 mu eps(u)) + grad p + A(f) u = -rho beta (T - T_ref) g,   div u = 0,
    dH/dt + u . grad H - div(k(T) grad T) = Q,        A(f) = C (1 - f)^2 / (f^3 + b),

with H the volumetric enthalpy (zero for the solid at the solidus temperature), T(H), f(H) and the Kirchhoff function
u(H) = integral of k dT exactly those of galerkin.phase_change. The flow is Taylor–Hood (P2 velocity, P1 pressure, the
operators of galerkin.navier_stokes); the enthalpy is P1 at the vertices, the space of the pressure. Every
backward-Euler step solves, in one Newton system on (u, p, H),

    rho M2 (u - u_old)/dt + A u + C(u) u + B^T p + D(f_h) u - F_b(T_h) = 0,     B u = 0,
    M (H - H_old)/dt + K1 u(H) + Hc T(H) - Bc + G - F + N(u) H + S(u, H) = 0,

the energy rows being galerkin.phase_change's (lumped mass, conduction in edge form, convection, flux and source
loads) plus the advection N_ij = int phi_i u_h . grad phi_j and its SUPG term S (tau lagged). B_kj = -int phi_k div
psi_j, so sum_i (N H)_i = sum_j H_j (B u)_j: with the continuity rows solved the advection moves heat and creates
none, and each step's heat balance is part of its convergence test. The Darcy term D_ij = int A(f_h) psi_i . psi_j
holds the solid still; f_h is the P1 interpolant of the nodal f(H), T_h that of T(H).

Newton is semismooth (the phase_change side rule at the kinks of f, T and u in H), with the phase_change line search,
relaxation and stopping rule on the energy rows and the flow rows solved to 1e-10 of their own scale, as in
galerkin.buoyant_flow. A step that does not converge raises MeltingConvectionConvergenceError. NumPy and SciPy only.
"""
import hashlib
import os
import pickle
import time as _time
from collections.abc import Mapping
from dataclasses import dataclass, fields
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _electrostatics_p2 as _p2
from . import _phase_change_common as _pcc
from ._conjugate_heat_common import supg_tau
from ._navier_stokes_common import NavierStokes
from ._phase_change_regions import STALL_ROUNDING, refuse_unresolved_drive
from ._public import ResultSurface, refuse_text
from ._rounding_floor import at_rounding, floored_ratio, rounding_stop
from .core.boundary import scalar_boundary_geometry
from .mesh import Mesh

__all__ = ["MeltingConvectionConvergenceError", "MeltingConvectionResult", "solve_melting_convection"]

#: Newton limits, galerkin.phase_change's: a step may take MAX_ITERATIONS + ITERATIONS_PER_NODE x (free enthalpy
#: nodes) iterations; line-search halvings; the energy rows' normalized residual target and rounding floor
MAX_ITERATIONS = 1000
ITERATIONS_PER_NODE = 8
MAX_HALVINGS = 20
ARMIJO = 1e-4
RESIDUAL_TARGET = 1e-12
FLOOR_TARGET = 1e-8
#: the momentum and continuity rows, each against its own scale (galerkin.buoyant_flow's tolerance)
FLOW_TOLERANCE = 1e-10
#: the per-step heat balance the solve checks before accepting a step (galerkin.phase_change's)
BALANCE_TOLERANCE = 1e-10
#: relaxation steps taken when the line search finds no descent (counted as iterations)
RELAXATION_STEPS = 5
#: max_solid_speed counts the P2 nodes all of whose triangles have f_h at most this at every vertex
SOLID_FRACTION = 0.01

_STABILIZATIONS = ("supg", "none")
#: the deliberate errors of the registered injection tests; all off outside them
_INJECTIONS = frozenset("abcde")


class MeltingConvectionConvergenceError(ValueError):
    """A backward-Euler step whose Newton iteration did not converge; no partial result.

    ``time_index`` is the index of the step's end time in the requested times, ``time`` that time in s, ``history``
    the normalized residuals (energy, momentum, continuity) of the iterations and ``reason`` why it stopped.
    """

    def __init__(self, time_index, *, time, history, reason):
        self.time_index = int(time_index)
        self.time = float(time)
        self.history = tuple(tuple(float(v) for v in row) for row in history)
        self.reason = str(reason)
        super().__init__(f"melting convection step to time index {self.time_index} (time={self.time!r}) did not "
                         f"converge: {self.reason}; last normalized residuals (energy, momentum, continuity) "
                         f"{list(self.history[-3:])}")


@dataclass(frozen=True, eq=False)
class MeltingConvectionResult(ResultSurface):
    """A planar melting history with convection in the melt: nodal rates in W and heat in J per metre of depth.

    The fields of galerkin.phase_change.PhaseChangeHeatResult, with the same meaning (time (Nt,) s; temperature,
    liquid_fraction, volumetric_enthalpy (Nt,N); heat_flux (Nt,M,2), the conduction flux -grad of the P1 Kirchhoff
    interpolant; the step rates (Nt-1,N) reaction, residual, heat storage, outward prescribed G and outward
    convective C; iteration_count and newton_residuals, the energy rows' normalized residuals), plus:
    advective_heat_rate_per_depth (Nt-1,N) W/m, the advection and SUPG rows (N(u) H + S); per step
    storage = generated + reaction - G - C - advective summed over the nodes, and the advective sum is
    sum_j (H_j - mean H)(B u)_j, the continuity residual applied to H (zero to the solver's tolerance).
    velocity (Nt, N + E, 2) m/s at the P2 dofs (the nodes, then the midpoints of ``velocity_edges``), zero at
    time[0]; pressure (Nt-1, N) Pa at the nodes, pressure[k] at time[k+1], zero mean (dynamic pressure; the
    hydrostatic rho g . x at T_ref is not included); melted_area (Nt,) m^2, sum_i w_i f_i with the lumped weights;
    max_solid_speed (Nt,) m/s, the largest |u| over the P2 nodes all of whose triangles have f_h <= 0.01 at every
    vertex (0 where there is none); momentum_residuals and continuity_residuals, per step the normalized residuals of
    those rows at every entry of newton_residuals.
    """
    time: np.ndarray
    temperature: np.ndarray
    liquid_fraction: np.ndarray
    volumetric_enthalpy: np.ndarray
    heat_flux: np.ndarray
    generated_heat_rate_per_depth: np.ndarray
    reaction_heat_rate_per_depth: np.ndarray
    residual_heat_rate_per_depth: np.ndarray
    heat_storage_rate_per_depth: np.ndarray
    stored_heat_per_depth: np.ndarray
    prescribed_node_ids: np.ndarray
    prescribed_temperature: np.ndarray
    node_coordinates: np.ndarray
    triangles: np.ndarray
    thermal_conductivity: dict
    volumetric_heat_capacity: dict
    volumetric_latent_heat: float
    solidus_temperature: float
    liquidus_temperature: float
    iteration_count: np.ndarray
    newton_residuals: tuple
    advective_heat_rate_per_depth: np.ndarray
    velocity: np.ndarray
    velocity_edges: np.ndarray
    pressure: np.ndarray
    melted_area: np.ndarray
    max_solid_speed: np.ndarray
    momentum_residuals: tuple
    continuity_residuals: tuple
    outward_prescribed_heat_rate_per_depth: np.ndarray | None = None
    outward_convective_heat_rate_per_depth: np.ndarray | None = None

    BASIS = "planar"
    UNITS = MappingProxyType({
        "time": "s", "temperature": "K", "liquid_fraction": "1", "volumetric_enthalpy": "J/m^3",
        "heat_flux": "W/m^2", "generated_heat_rate_per_depth": "W/m", "reaction_heat_rate_per_depth": "W/m",
        "residual_heat_rate_per_depth": "W/m", "heat_storage_rate_per_depth": "W/m",
        "stored_heat_per_depth": "J/m", "prescribed_temperature": "K", "node_coordinates": "m",
        "thermal_conductivity": "W/(m K)", "volumetric_heat_capacity": "J/(m^3 K)",
        "volumetric_latent_heat": "J/m^3", "solidus_temperature": "K", "liquidus_temperature": "K",
        "iteration_count": "1", "advective_heat_rate_per_depth": "W/m", "velocity": "m/s", "pressure": "Pa",
        "melted_area": "m^2", "max_solid_speed": "m/s", "outward_prescribed_heat_rate_per_depth": "W/m",
        "outward_convective_heat_rate_per_depth": "W/m"})

    def __post_init__(self):
        integer = {"prescribed_node_ids", "triangles", "iteration_count", "velocity_edges"}
        for f in fields(self):
            value = getattr(self, f.name)
            if isinstance(value, np.ndarray):
                copy = np.array(value, dtype="<i8" if f.name in integer else "<f8", copy=True)
                copy.flags.writeable = False
                object.__setattr__(self, f.name, copy)


# -- inputs ----------------------------------------------------------------------------------------

def _vector2(value, name):
    if isinstance(value, (str, bytes)) or isinstance(value, Mapping):
        raise ValueError(f"{name} must be a finite real 2-vector")
    array = np.asarray(value)
    if array.shape != (2,) or array.dtype.kind not in "iuf" or not np.all(np.isfinite(array.astype(float))):
        raise ValueError(f"{name} must be a finite real 2-vector, got {value!r}")
    return array.astype(float)


def _exterior_edges(triangles):
    local = np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]])
    key = np.sort(local, axis=1)
    _unique, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    return local[counts[inverse.ravel()] == 1]


def _wall_mesh(mesh):
    """The mesh with one tag "wall" on its whole exterior boundary (the no-slip boundary); a triangle with all three
    vertices on it is refused, as galerkin.buoyant_flow refuses it."""
    exterior = _exterior_edges(mesh.triangles)
    on_wall = np.zeros(mesh.num_nodes, dtype=bool)
    on_wall[exterior.ravel()] = True
    corner = np.flatnonzero(on_wall[mesh.triangles].all(axis=1))
    if len(corner):
        k = int(corner[0])
        centre = mesh.nodes[mesh.triangles[k]].mean(axis=0)
        raise ValueError(f"triangle {k} (centroid ({centre[0]:.6g}, {centre[1]:.6g})) is a corner triangle: all three "
                         "of its vertices lie on the no-slip boundary, where Taylor–Hood loses inf-sup stability "
                         "(a spurious pressure mode); split it at its centroid so every triangle has a vertex inside")
    return Mesh(mesh.nodes, mesh.triangles, {"wall": np.flatnonzero(on_wall)}, {"wall": exterior})


def _scatter(rows, cols, local, shape):
    """The sparse matrix of the element blocks local (T, a, b) at rows (T, a) and columns (T, b)."""
    a, b = local.shape[1], local.shape[2]
    return sp.csr_matrix((local.ravel(), (np.repeat(rows, b, axis=1).ravel(), np.tile(cols, (1, a)).ravel())), shape)


# -- the solve -------------------------------------------------------------------------------------

def solve_melting_convection(mesh, *, thermal_conductivity, volumetric_heat_capacity, volumetric_latent_heat,
                             solidus_temperature, liquidus_temperature, mass_density, dynamic_viscosity,
                             isobaric_expansion_coefficient, reference_temperature, gravitational_acceleration,
                             porosity_constant, porosity_offset, time, initial_temperature, prescribed_temperature,
                             heat_source_density=None, inward_heat_flux=None, convection=None, stabilization="supg"):
    """Transient 2D melting and freezing with natural convection in the melt (enthalpy–porosity), backward Euler, SI.

    The thermal inputs are those of galerkin.phase_change.solve_phase_change_heat with the lumped mass:
    thermal_conductivity k > 0 W/(m K) and volumetric_heat_capacity c > 0 J/(m^3 K), each a scalar or
    {"solid": value, "liquid": value}; volumetric_latent_heat L >= 0 J/m^3 between solidus_temperature and
    liquidus_temperature (K, equal for an isothermal change); time: increasing seconds (non-uniform steps allowed),
    at least two; initial_temperature (N,) K; prescribed_temperature {node: K or callback(time)} (with an
    isothermal change a value equal to the melting temperature is refused); heat_source_density None or W/m^3;
    inward_heat_flux {tag: W/m^2} and convection {tag: (h, ambient K)} constants on mesh.boundary_edges tags.

    The melt: mass_density rho > 0 kg/m^3, dynamic_viscosity mu > 0 Pa s and isobaric_expansion_coefficient beta
    1/K, constant (Boussinesq: the density varies only in the buoyancy -rho beta (T - T_ref) g, which acts in every
    phase); reference_temperature T_ref K; gravitational_acceleration g (2,) m/s^2. porosity_constant C > 0
    kg/(m^3 s) and porosity_offset b > 0 (no defaults) give the Darcy sink A(f) = C (1 - f)^2 / (f^3 + b) that
    holds the solid still. The velocity starts at zero and is zero on the whole boundary (no slip); every
    triangle needs a vertex off the boundary (split corner triangles at their centroids). stabilization: "supg"
    (default; the energy rows' streamline-upwind term, tau lagged) or "none".

    Returns MeltingConvectionResult; a step that does not converge raises MeltingConvectionConvergenceError.
    See docs/packages/galerkin/melting_convection.md.
    """
    return _solve(mesh, thermal_conductivity=thermal_conductivity, volumetric_heat_capacity=volumetric_heat_capacity,
                  volumetric_latent_heat=volumetric_latent_heat, solidus_temperature=solidus_temperature,
                  liquidus_temperature=liquidus_temperature, mass_density=mass_density,
                  dynamic_viscosity=dynamic_viscosity, isobaric_expansion_coefficient=isobaric_expansion_coefficient,
                  reference_temperature=reference_temperature, gravitational_acceleration=gravitational_acceleration,
                  porosity_constant=porosity_constant, porosity_offset=porosity_offset, time=time,
                  initial_temperature=initial_temperature, prescribed_temperature=prescribed_temperature,
                  heat_source_density=heat_source_density, inward_heat_flux=inward_heat_flux, convection=convection,
                  stabilization=stabilization)


def _code_digest():
    """sha256 of every source file of the galerkin package: a checkpoint is continued only by the same code."""
    root = os.path.dirname(os.path.abspath(__file__))
    digest = hashlib.sha256()
    for folder, dirs, files in sorted(os.walk(root)):
        dirs.sort()
        for name in sorted(files):
            if name.endswith(".py"):
                path = os.path.join(folder, name)
                digest.update(os.path.relpath(path, root).encode() + b"\0")
                with open(path, "rb") as handle:
                    digest.update(handle.read())
    return digest.hexdigest()


def _machine():
    """numpy, scipy, the OpenBLAS each loads and its kernel, and the CPU, for the segments of a checkpointed run."""
    import ctypes
    import glob

    import scipy
    out = dict(numpy=np.__version__, scipy=scipy.__version__)
    for module, suffix in ((np, "64_"), (scipy, "")):
        libs = sorted(glob.glob(os.path.join(os.path.dirname(os.path.dirname(module.__file__)),
                                             module.__name__ + ".libs", "*openblas*")))
        config = "unknown"
        for lib in libs:
            try:
                get = getattr(ctypes.CDLL(lib), f"scipy_openblas_get_config{suffix}")
                get.restype = ctypes.c_char_p
                config = get().decode()
            except (OSError, AttributeError):
                pass
        out[f"{module.__name__}_blas"] = config
    try:
        with open("/proc/cpuinfo") as handle:
            out["cpu"] = next((line.split(":", 1)[1].strip() for line in handle if line.startswith("model name")),
                              "unknown")
    except OSError:
        out["cpu"] = "unknown"
    return out


def _run_fingerprint(arrays, n_u, parameters):
    """What a checkpoint must match to be continued: the code, the time levels, the start, the mesh, the prescribed
    nodes and the inputs (a prescribed temperature that varies in time enters by its first values only)."""
    digest = hashlib.sha256(_code_digest().encode())
    for array in arrays:
        digest.update(np.ascontiguousarray(array, dtype=float).tobytes())
    digest.update(repr((int(n_u), parameters)).encode())
    return digest.hexdigest()


def _save_checkpoint(path, state):
    path = os.fspath(path)
    with open(path + ".tmp", "wb") as handle:
        pickle.dump(state, handle, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(path + ".tmp", path)


def _load_checkpoint(path, run):
    path = os.fspath(path)
    if not os.path.exists(path):
        return None
    with open(path, "rb") as handle:                  # written by _save_checkpoint of this module only
        state = pickle.load(handle)
    if state.get("run") != run:
        raise ValueError(f"checkpoint {path} belongs to another run (its inputs or the galerkin code differ)")
    return state


def _solve(mesh, *, thermal_conductivity, volumetric_heat_capacity, volumetric_latent_heat, solidus_temperature,
           liquidus_temperature, mass_density, dynamic_viscosity, isobaric_expansion_coefficient,
           reference_temperature, gravitational_acceleration, porosity_constant, porosity_offset, time,
           initial_temperature, prescribed_temperature, heat_source_density=None, inward_heat_flux=None,
           convection=None, stabilization="supg", wall_velocity=None, inject=(), check_balance=True,
           diagnostics=None, checkpoint=None):
    """solve_melting_convection, with the test hooks: wall_velocity, a callback (x, y) -> (..., 2) of the wall's
    velocity (a lid-driven cavity for the comparison with galerkin.transient_navier_stokes; version 1 has no public
    moving wall); inject, letters of the registered injections (a: advection of the P2 interpolant of T(H); b: no
    Darcy term; c: buoyancy sign flipped; d: no dD/dH in the Jacobian; e: SUPG weight phi_i); check_balance=False,
    a step converges without its heat balance (only with an injection, so that the balance gate judges the result);
    diagnostics, a list that receives one record per iteration; checkpoint, (path, every) or (path, every,
    segments): the state after every every-th step (u, p, H and what the result keeps) is written to path, and a
    run started with an existing path continues after its last saved step (the long studies; refused if the file is
    of another run or other code); segments, a list, receives one entry per process (first and last step, numpy,
    scipy, BLAS and CPU, wall time)."""
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity),
                        ("volumetric_latent_heat", volumetric_latent_heat),
                        ("solidus_temperature", solidus_temperature),
                        ("liquidus_temperature", liquidus_temperature), ("mass_density", mass_density),
                        ("dynamic_viscosity", dynamic_viscosity),
                        ("isobaric_expansion_coefficient", isobaric_expansion_coefficient),
                        ("reference_temperature", reference_temperature),
                        ("gravitational_acceleration", gravitational_acceleration),
                        ("porosity_constant", porosity_constant), ("porosity_offset", porosity_offset),
                        ("time", time), ("initial_temperature", initial_temperature),
                        ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    if not isinstance(stabilization, str) or stabilization not in _STABILIZATIONS:
        raise ValueError(f"stabilization must be 'supg' or 'none', got {stabilization!r}")
    inject = frozenset(inject)
    if not inject <= _INJECTIONS:
        raise ValueError(f"unknown injections {sorted(inject - _INJECTIONS)}")
    if not check_balance and not inject:
        raise ValueError("check_balance=False is for the injection tests only")
    k = _pcc.phases(thermal_conductivity, "thermal_conductivity")
    c = _pcc.phases(volumetric_heat_capacity, "volumetric_heat_capacity")
    latent = _pcc.real(volumetric_latent_heat, "volumetric_latent_heat")
    if latent < 0:
        raise ValueError(f"volumetric_latent_heat must be >= 0, got {latent!r}")
    Ts = _pcc.real(solidus_temperature, "solidus_temperature")
    Tl = _pcc.real(liquidus_temperature, "liquidus_temperature")
    if Ts > Tl:
        raise ValueError(f"solidus_temperature {Ts!r} exceeds liquidus_temperature {Tl!r}")
    law = _pcc.Material(k, c, latent, Ts, Tl)
    rho = _pcc.positive(mass_density, "mass_density")
    mu = _pcc.positive(dynamic_viscosity, "dynamic_viscosity")
    beta = _pcc.real(isobaric_expansion_coefficient, "isobaric_expansion_coefficient")
    t_ref = _pcc.real(reference_temperature, "reference_temperature")
    g = _vector2(gravitational_acceleration, "gravitational_acceleration")
    darcy_c = _pcc.positive(porosity_constant, "porosity_constant")
    darcy_b = _pcc.positive(porosity_offset, "porosity_offset")

    times = np.array(time, dtype=float) if not isinstance(time, (str, bytes)) else None
    if times is None or times.ndim != 1 or len(times) < 2 or not np.all(np.isfinite(times)) \
            or np.any(times < 0) or np.any(np.diff(times) <= 0):
        raise ValueError("time must be a 1D array of at least two finite, nonnegative, strictly increasing seconds")
    n = mesh.num_nodes
    T0 = np.array(initial_temperature, dtype=float)
    if T0.shape != (n,) or not np.all(np.isfinite(T0)):
        raise ValueError(f"initial_temperature must be finite with shape ({n},)")
    source = 0.0 if heat_source_density is None else _pcc.real(heat_source_density, "heat_source_density")

    # -- the energy rows: galerkin.phase_change's, lumped ----------------------------------------------------------
    dirichlet = _pcc.dirichlet(prescribed_temperature, n)
    fixed = np.array(list(dirichlet), dtype=int)
    free = np.setdiff1d(np.arange(n), fixed)
    K1, _M, weights = _pcc.element_system(mesh, True)
    K1, edges = _pcc.edge_form(K1, n)
    G, Hc, B = _pcc.boundary_terms(mesh, inward_heat_flux, convection)
    scalar_boundary_geometry(mesh, mesh.nodes, mesh.triangles, dirichlet, inward_heat_flux, convection)
    natural = bool(inward_heat_flux) or bool(convection)
    F = source * weights

    def boundary_values(t, index):
        d = _pcc.sample(dirichlet, t)
        if latent > 0 and law.width == 0 and np.any(d == Ts):
            raise ValueError(f"a prescribed temperature at time index {index} equals the isothermal melting "
                             f"temperature {Ts!r}: its enthalpy is not determined")
        return d

    d0 = boundary_values(times[0], 0)
    if len(fixed):
        gap, rounding = np.abs(T0[fixed] - d0), 32 * np.finfo(float).eps
        given = np.maximum(np.abs(T0[fixed]), np.abs(d0))
        if np.any(gap > rounding * given) and np.any(gap > rounding * np.maximum(given, min(1.0, max(
                abs(Ts), abs(Tl), np.max(np.abs(T0)), *(np.max(np.abs(_pcc.sample(dirichlet, t))) for t in times))))):
            raise ValueError("initial_temperature disagrees with the prescribed temperature at time[0]")
    if not inward_heat_flux and not source:
        refuse_unresolved_drive([T0, [Ts, Tl], *(_pcc.sample(dirichlet, t) for t in times),
                                 [float(pair[1]) for pair in (convection or {}).values()]])

    # -- the flow rows: galerkin.navier_stokes's Taylor–Hood system, no slip on the whole boundary -----------------
    walls = _wall_mesh(mesh)
    fl = NavierStokes(walls, rho, mu, {"wall": (0.0, 0.0) if wall_velocity is None else wall_velocity}, None, None)
    n2, tri, cells = fl.n2, mesh.triangles, fl.space.cells
    if not np.array_equal(cells[:, :3], tri):
        raise RuntimeError("the P2 space does not keep the triangles' vertex order")
    n_u = 2 * n2
    fixed_u = np.concatenate([fl.fixed, fl.fixed + n2])
    free_u = np.setdiff1d(np.arange(n_u), fixed_u)
    held_u = np.zeros(n_u)
    if len(fl.fixed):
        values = np.array([fl.held[dof] for dof in fl.fixed.tolist()])
        held_u[fl.fixed], held_u[fl.fixed + n2] = values[:, 0], values[:, 1]
    free_p = np.arange(1, n)                   # an enclosed flow: the first pressure node is held, then zero mean
    # nothing drives the flow: u = 0, p = 0 solve its rows exactly, and every iterate is set there (as
    # galerkin.buoyant_flow sets a part nothing drives)
    still = not np.any(g) and not np.any(held_u)
    h0 = n_u + n                                    # offsets of the unknowns: velocity 0, pressure n_u, enthalpy h0
    position = np.full(h0 + n, -1)                  # each unknown's place among the free ones (-1: held)
    unknowns = np.concatenate([free_u, n_u + free_p, h0 + free])
    position[unknowns] = np.arange(len(unknowns))
    n_free = len(unknowns)

    W, P2, P1 = fl.weights, fl.p2_values, fl.p1_values                           # (T, Q), (Q, 6), (Q, 3)
    grad1 = _p2.affine_geometry(mesh)[0]                                          # (T, 3, 2) P1 gradients
    grad2 = fl.gradients                                                          # (T, Q, 6, 2)
    vel_rows = [cells + comp * n2 for comp in range(2)]
    vv = np.einsum("tq,qi,qj->tij", W, P2, P2)                                     # int psi_i psi_j
    vp = np.einsum("tq,qi,qa->tia", W, P2, P1)                                     # int psi_i phi_a
    pv = np.swapaxes(vp, 1, 2)
    pp22 = np.einsum("qi,qj->qij", P2, P2).reshape(len(P2), 36)                    # psi_i psi_j by point
    pp21 = np.einsum("qi,qa->qia", P2, P1).reshape(len(P2), 18)                    # psi_i phi_a by point
    n_t = len(tri)
    mass2 = sum(_scatter(r, r, rho * vv, (n_u, n_u)) for r in vel_rows).tocsr()
    abs_mass2 = abs(mass2)
    sign = -1.0 if "c" in inject else 1.0
    # + rho beta g_c int (T_h - T_ref) psi_i: the buoyancy term of the momentum rows (minus the load F_b)
    buoy = sp.vstack([_scatter(cells, tri, sign * rho * beta * g[comp] * vp, (n2, n)) for comp in range(2)]).tocsr()
    abs_buoy = abs(buoy)
    B_all = fl.B.tocsr()                                                          # (N, 2 n2), -int phi_k div psi_j
    abs_B = abs(B_all)
    A_visc = fl.A.tocsr()
    abs_A = abs(A_visc)
    c_l, k_l = law.cl, law.kl
    centroid = _p2.basis(np.full((1, 3), 1.0 / 3.0))[0]
    if "a" in inject:                                   # the P2 interpolant: midpoints at T of the mean enthalpy
        space_edges = fl.space.edges
        adv2 = np.einsum("tq,qa,tqkc->tqakc", W, P1, grad2)                       # int phi_a grad psi_k, by point

    abs_K1 = abs(K1)
    abs_Hc = abs(Hc) if Hc is not None else None
    B0 = B - Hc @ np.full(n, T0[0]) if Hc is not None else None
    lumped = sp.diags_array(weights).tocsr()

    def darcy(f):
        if "b" in inject:
            return np.zeros_like(f), np.zeros_like(f)
        q = f ** 3 + darcy_b
        value = darcy_c * (1.0 - f) ** 2 / q
        slope = darcy_c * (-2.0 * (1.0 - f) * q - (1.0 - f) ** 2 * 3.0 * f ** 2) / q ** 2
        return value, slope

    def evaluate(u, p, H, u_old, H_old, dt, side=None, jacobian=False):
        """Residuals, their scales and (with ``jacobian``) the Jacobian blocks at the state (u, p, H)."""
        out = {}
        Hbar = float(np.mean(H))
        Hs = H - Hbar
        T, dT = law.temperature(H, side)
        kir, dkir = law.kirchhoff(H, side)
        f = law.liquid_fraction(H)
        u_local = np.stack([u[:n2][cells], u[n2:][cells]], axis=-1)                  # (T, 6, 2)
        u_q = np.matmul(P2[None], u_local)                                           # (T, Q, 2)
        f_q = f[tri] @ P1.T
        A_q, dA_q = darcy(f_q)
        d_loc = ((W * A_q) @ pp22).reshape(n_t, 6, 6)                                 # int A(f_h) psi_i psi_j
        # D u and its size |D| |u|, triangle by triangle
        Du = np.concatenate([np.bincount(cells.ravel(), weights=np.matmul(d_loc, u_local[..., comp, None]).ravel(),
                                         minlength=n2) for comp in range(2)])
        Du_size = np.concatenate([np.bincount(cells.ravel(), weights=np.matmul(
            np.abs(d_loc), np.abs(u_local[..., comp, None])).ravel(), minlength=n2) for comp in range(2)])
        C = fl.oseen(u)
        # momentum
        Fb = buoy @ (T - t_ref)
        storage_u = mass2 @ (u - u_old) / dt
        R_u = storage_u + A_visc @ u + C @ u + fl.B.T @ p + Du + Fb
        s_u = (abs_mass2 @ (np.abs(u) + np.abs(u_old)) / dt + abs_A @ np.abs(u) + abs(C) @ np.abs(u)
               + abs_B.T @ np.abs(p) + Du_size + np.abs(Fb))
        absolute_u = s_u + abs_buoy @ (np.abs(T) + abs(t_ref))
        # continuity
        Bu = B_all @ u
        s_p = abs_B @ np.abs(u)
        # energy: phase_change's rows
        storage = weights * (H - H_old) / dt
        R_H = storage + _pcc.edge_conduction(edges, kir, n) + G - F
        scale = weights * np.abs(H - H_old) / dt + abs_K1 @ np.abs(kir) + np.abs(G) + np.abs(F)
        target = weights * np.abs(H - H_old) / dt + _pcc.edge_conduction_size(edges, kir, n) + np.abs(G) + np.abs(F)
        conv = None
        if Hc is not None:
            conv = Hc @ (T - T0[0]) - B0
            R_H = R_H + conv
            scale = scale + abs_Hc @ np.abs(T) + np.abs(B)
            target = target + abs_Hc @ np.abs(T - T0[0]) + np.abs(B0)
        # advection N(u) H (rows sum to zero, so it acts on H - mean H) and SUPG
        stream = np.matmul(u_q, np.swapaxes(grad1, 1, 2))                           # u_h . grad phi_a (T, Q, 3)
        grad_H = np.einsum("ta,tac->tc", Hs[tri], grad1)                             # (T, 2)
        if "a" in inject:
            T2 = np.concatenate([T, law.temperature(0.5 * (H[space_edges[:, 0]] + H[space_edges[:, 1]]))[0]])
            adv_op = c_l * np.einsum("tqakc,tqc->tak", adv2, u_q)
            N = _scatter(tri, cells, adv_op, (n, n2))
            adv = N @ T2
            abs_adv = abs(N) @ np.abs(T2)
            adv_target = abs_adv
        else:
            n_loc = np.matmul(np.swapaxes(W[..., None] * P1[None], 1, 2), stream)    # int phi_a u_h . grad phi_b
            H_local = Hs[tri]
            adv = np.bincount(tri.ravel(), weights=np.matmul(n_loc, H_local[..., None]).ravel(), minlength=n)
            # the sizes by triangle: |N_ab| |H_b - H_a| (the rows act on differences) and |N_ab| |H_b|
            adv_target = np.bincount(tri.ravel(), weights=(np.abs(n_loc) * np.abs(
                H_local[:, None, :] - H_local[:, :, None])).sum(axis=2).ravel(), minlength=n)
            abs_adv = np.bincount(tri.ravel(), weights=np.matmul(np.abs(n_loc), np.abs(H[tri])[..., None]).ravel(),
                                  minlength=n)
        tau = np.zeros(len(tri))
        if stabilization == "supg":
            u_c = np.einsum("i,tic->tc", centroid, u_local)
            speed = np.linalg.norm(u_c, axis=1)
            projected = np.abs(np.einsum("tc,tac->ta", u_c, grad1)).sum(axis=1)
            h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
            tau = supg_tau(speed, h_stream, np.full(len(tri), c_l), np.full(len(tri), k_l), 1)   # lagged
            weight = np.broadcast_to(P1[None], stream.shape) if "e" in inject else stream
            strong = ((H - H_old)[tri] @ P1.T / dt + np.matmul(u_q, grad_H[..., None])[..., 0] - source)
            s_loc = tau[:, None] * np.matmul((W * strong)[:, None, :], weight)[:, 0]
            S = np.bincount(tri.ravel(), weights=s_loc.ravel(), minlength=n)
            s_size = np.bincount(tri.ravel(), weights=(tau[:, None] * np.matmul(
                (W * np.abs(strong))[:, None, :], np.abs(weight))[:, 0]).ravel(), minlength=n)
            adv, abs_adv, adv_target = adv + S, abs_adv + s_size, adv_target + s_size
        R_H = R_H + adv
        scale = scale + abs_adv
        target = target + adv_target
        absolute = scale + weights * (np.abs(H) + np.abs(H_old)) / dt
        out.update(R_u=R_u, s_u=s_u, absolute_u=absolute_u, Bu=Bu, s_p=s_p, R_H=R_H, scale=scale, target=target,
                   absolute=absolute, storage=storage, conv=conv, adv=adv, T=T, f=f, Hbar=Hbar, C=C)
        if not jacobian:
            return out
        # -- the Jacobian (tau not differentiated), assembled once on the free unknowns ------------------------------
        rows, cols, vals = [], [], []

        def local(r, c, block, ro, co):
            a, b = block.shape[1], block.shape[2]
            rows.append((np.repeat(r, b, axis=1) + ro).ravel())
            cols.append((np.tile(c, (1, a)) + co).ravel())
            vals.append(block.ravel())

        def matrix(m, ro, co, column_scale=None):
            m = m.tocoo()
            rows.append(m.row + ro)
            cols.append(m.col + co)
            vals.append(m.data if column_scale is None else m.data * column_scale[m.col])

        moving = bool(np.any(u))
        matrix(mass2, 0, 0)
        vals[-1] = vals[-1] / dt
        matrix(A_visc, 0, 0)
        if moving:                                          # C(0) = 0 and its Newton part vanishes at u = 0
            matrix(C, 0, 0)
            matrix(fl.newton_part(u), 0, 0)
        for r in vel_rows:
            local(r, r, d_loc, 0, 0)
        matrix(B_all, n_u, 0)
        matrix(B_all.T, 0, n_u)
        matrix(buoy, 0, h0, dT)
        df = law.liquid_fraction_slope(H, side)
        if "d" not in inject and moving:
            for comp in range(2):
                block = ((W * dA_q * u_q[..., comp]) @ pp21).reshape(n_t, 6, 3) * df[tri][:, None, :]
                local(vel_rows[comp], tri, block, 0, h0)
        rows.append(np.arange(n) + h0)
        cols.append(np.arange(n) + h0)
        vals.append(weights / dt)
        matrix(K1, h0, h0, dkir)
        if Hc is not None:
            matrix(Hc, h0, h0, dT)
        if "a" in inject:
            ends = space_edges
            rows_e = np.concatenate([np.arange(n), n + np.arange(len(ends)), n + np.arange(len(ends))])
            cols_e = np.concatenate([np.arange(n), ends[:, 0], ends[:, 1]])
            d_mid = law.temperature(0.5 * (H[ends[:, 0]] + H[ends[:, 1]]), None)[1]
            vals_e = np.concatenate([dT, 0.5 * d_mid, 0.5 * d_mid])
            matrix(N @ sp.csr_matrix((vals_e, (rows_e, cols_e)), (n2, n)), h0, h0)
            gradT2 = np.einsum("tqkc,tk->tqc", grad2, T2[cells])                       # (T, Q, 2)
            for comp in range(2):
                local(tri, vel_rows[comp], c_l * np.einsum("tq,qa,qk,tq->tak", W, P1, P2, gradT2[..., comp]), h0, 0)
        else:
            local(tri, tri, n_loc, h0, h0)
            for comp in range(2):
                local(tri, vel_rows[comp], pv * grad_H[:, comp, None, None], h0, 0)
        if stabilization == "supg" and moving:
            dS_dH = tau[:, None, None] * np.matmul(np.swapaxes(W[..., None] * weight, 1, 2), P1[None] / dt + stream)
            local(tri, tri, dS_dH, h0, h0)
            for comp in range(2):
                second = np.matmul(np.swapaxes(W[..., None] * weight, 1, 2), P2[None]) * grad_H[:, comp, None, None]
                if "e" not in inject:
                    second = second + ((W * strong) @ P2)[:, None, :] * grad1[:, :, comp, None]
                local(tri, vel_rows[comp], tau[:, None, None] * second, h0, 0)
        r_all, c_all, v_all = (np.concatenate(x) for x in (rows, cols, vals))
        r_new, c_new = position[r_all], position[c_all]
        kept = (r_new >= 0) & (c_new >= 0)
        out["J"] = sp.csc_matrix((v_all[kept], (r_new[kept], c_new[kept])), (n_free, n_free))
        return out

    def norms(e):
        """(energy, momentum, continuity) normalized residuals: galerkin.phase_change's for the energy rows, each
        flow group against its own scale with galerkin.buoyant_flow's floor."""
        r_H = floored_ratio(e["R_H"][free], e["target"][free], e["absolute"][free], RESIDUAL_TARGET) if len(free) \
            else 0.0
        r_u = floored_ratio(e["R_u"][free_u], e["s_u"][free_u], e["absolute_u"][free_u], FLOW_TOLERANCE)
        r_p = floored_ratio(e["Bu"][free_p], e["s_p"][free_p], e["s_p"][free_p], FLOW_TOLERANCE)
        return r_H, r_u, r_p

    def denominators(e):
        """The per-block scalar scales of the line search's norm (the floored_ratio denominators)."""
        eps, tiny = float(np.finfo(float).eps), float(np.finfo(float).tiny)

        def den(scale, absolute, tol):
            if not len(scale):
                return 1.0
            return max(float(np.max(scale)), 100.0 * eps / tol * float(np.max(absolute)), tiny)
        return (den(e["target"][free], e["absolute"][free], RESIDUAL_TARGET),
                den(e["s_u"][free_u], e["absolute_u"][free_u], FLOW_TOLERANCE),
                den(e["s_p"][free_p], e["s_p"][free_p], FLOW_TOLERANCE))

    def merit(e, scales):
        """The 2-norm of the block-scaled free residual."""
        return float(np.sqrt(np.sum((e["R_H"][free] / scales[0]) ** 2) + np.sum((e["R_u"][free_u] / scales[1]) ** 2)
                             + np.sum((e["Bu"][free_p] / scales[2]) ** 2)))

    def at_floor(e):
        """galerkin.phase_change's floor test on the energy rows."""
        R = e["R_H"]
        if len(free) == 0 or at_rounding(R[free], e["absolute"][free], STALL_ROUNDING):
            return True
        return float(np.max(np.abs(R[free]))) <= FLOOR_TARGET * max(float(np.max(e["target"][free])),
                                                                    float(np.finfo(float).tiny))

    def balance(e, H, u):
        """(imbalance, bound) of a step: galerkin.phase_change's, the bound with sum_j |H_j - mean H| |(B u)_j|."""
        R, storage, conv = e["R_H"], e["storage"], e["conv"]
        out_c = conv if conv is not None else np.zeros(n)
        reaction = R[fixed].sum() if len(fixed) else 0.0
        imbalance = storage.sum() - (F.sum() + reaction - G.sum() - out_c.sum())
        bound = (np.abs(storage).sum() + np.abs(F).sum() + (np.abs(R[fixed]).sum() if len(fixed) else 0.0)
                 + np.abs(G).sum() + np.abs(out_c).sum())
        bound += float(np.sum(np.abs(H - e["Hbar"]) * np.abs(e["Bu"])))
        return float(imbalance), float(bound)

    def balanced(e, H, u, H_old, dt):
        if not check_balance:
            return True
        imbalance, bound = balance(e, H, u)
        level = 0.0
        if Hc is not None:
            level = float((abs_Hc @ (np.abs(e["T"]) + abs(float(T0[0])) + abs(law.Ts) + abs(law.Tl)) + np.abs(B)).sum())
        return _pcc.balance_kept(imbalance, bound, float(e["absolute"].sum()), level, BALANCE_TOLERANCE)

    n_fu, n_fp = len(free_u), len(free_p)

    def vector(e):
        return np.concatenate([e["R_u"][free_u], e["Bu"][free_p], e["R_H"][free]])

    def solve(J, rhs):
        """J x = rhs by the LU of S J S (COLAMD) and one refinement step. S = diag(1/sqrt|J_ii|), and on the
        pressure rows (zero diagonal) 1/sqrt of the Schur diagonal sum_i B_ki^2 / |J_ii|: the same Newton step in
        exact arithmetic. Without it the Darcy rows (A(0) H^2 / mu = C*/b, 1e14 in E1) leave the pressure pivots of
        the solid at the rounding of their columns, and the factor is singular in working precision."""
        J = J.tocsc()
        d = np.abs(J.diagonal())
        s = np.ones(len(d))
        zero = d == 0
        s[~zero] = 1.0 / np.sqrt(d[~zero])
        if zero.any():
            coupling = J.tocsr()[np.flatnonzero(zero)][:, np.flatnonzero(~zero)]
            schur = np.asarray(coupling.multiply(coupling) @ (1.0 / d[~zero])).ravel()
            s[np.flatnonzero(zero)[schur > 0]] = 1.0 / np.sqrt(schur[schur > 0])
        S = sp.diags_array(s)
        lu = splu((S @ J @ S).tocsc(), permc_spec="COLAMD")
        x = s * lu.solve(s * rhs)
        return x + s * lu.solve(s * (rhs - J @ x))                      # one refinement step

    def apply(u, p, H, delta, alpha=1.0):
        u, p, H = u.copy(), p.copy(), H.copy()
        u[free_u] += alpha * delta[:n_fu]
        p[free_p] += alpha * delta[n_fu:n_fu + n_fp]
        H[free] += alpha * delta[n_fu + n_fp:]
        if still:
            u[:], p[:] = 0.0, 0.0
        return u, p, H

    def newton_direction(u, p, H, u_old, H_old, dt, e):
        """The semismooth Newton step; an enthalpy node exactly at a kink takes the side the step moves it to."""
        side = -np.sign(e["R_H"])
        for _ in range(3):
            ej = evaluate(u, p, H, u_old, H_old, dt, side, jacobian=True)
            delta = solve(ej["J"], -vector(ej))
            dH = np.zeros(n)
            dH[free] = delta[n_fu + n_fp:]
            kink = law.at_kink(H) & (dH != 0)
            wrong = kink & (np.sign(dH) != side)
            if not wrong.any():
                break
            side = np.where(wrong, np.sign(dH), side)
        return delta

    def relax(u, p, H, u_old, H_old, dt, e):
        """galerkin.phase_change's relaxation (M/dt + mu K1) dH = -R_H, mu >= max du/dH, then one Newton solve of
        the (u, p) rows at the new H."""
        J = lumped / dt + law.max_slope * K1
        if Hc is not None:
            J = J + Hc * max(1.0 / min(law.cs, law.cl), 1.0 / law.mushy_capacity)
        H = H.copy()
        if len(free):
            H[free] += splu(J.tocsc()[free][:, free].tocsc()).solve(-e["R_H"][free])
        ej = evaluate(u, p, H, u_old, H_old, dt, jacobian=True)
        Jf = ej["J"][:n_fu + n_fp, :n_fu + n_fp]
        step = solve(Jf, -np.concatenate([ej["R_u"][free_u], ej["Bu"][free_p]]))
        u, p = u.copy(), p.copy()
        u[free_u] += step[:n_fu]
        p[free_p] += step[n_fu:]
        if still:
            u[:], p[:] = 0.0, 0.0
        return u, p, H

    def record(i, iteration, kind, e, H, r, alpha=None):
        if diagnostics is not None:
            def zones(tol):
                return np.select([H < -tol, H <= tol, H < law.Hl - tol, H <= law.Hl + tol], [0, 1, 2, 3], 4)[free]
            diagnostics.append(dict(time_index=i, iteration=iteration, kind=kind, zones=zones(0.0).astype(np.int8),
                                    zones_tolerant=zones(1e-12 * max(law.Hl, law.cl, 1.0)).astype(np.int8),
                                    residuals=tuple(r), alpha=alpha))

    def step(i, u_old, p_old, H_old, d):
        dt = times[i] - times[i - 1]
        H = H_old.copy()
        H[fixed] = law.enthalpy(d)
        u = u_old.copy()
        u[fixed_u] = held_u[fixed_u]
        p = p_old.copy()
        e = evaluate(u, p, H, u_old, H_old, dt)
        r, r_u, r_p = norms(e)
        flow = max(r_u, r_p)
        history = [(r, r_u, r_p)]
        energy = [r]
        record(i, 0, "start", e, H, history[-1])
        iterations, relaxing = 0, 0
        cap = MAX_ITERATIONS + ITERATIONS_PER_NODE * len(free)
        while (len(free) or n_fu) and (r > RESIDUAL_TARGET or (iterations == 0 and r > 0) or flow > FLOW_TOLERANCE
                                       or not balanced(e, H, u, H_old, dt)):
            if iterations >= cap:
                raise MeltingConvectionConvergenceError(
                    i, time=times[i], history=history,
                    reason=f"{cap} iterations (normalized residuals {r:.3g}, {r_u:.3g}, {r_p:.3g})")
            iterations += 1
            if relaxing:
                relaxing -= 1
                u, p, H = relax(u, p, H, u_old, H_old, dt, e)
                e = evaluate(u, p, H, u_old, H_old, dt)
                r, r_u, r_p = norms(e)
                flow = max(r_u, r_p)
                history.append((r, r_u, r_p))
                energy.append(r)
                record(i, iterations, "relax", e, H, history[-1])
                continue
            delta = newton_direction(u, p, H, u_old, H_old, dt, e)
            full = evaluate(*apply(u, p, H, delta), u_old, H_old, dt)
            scales = tuple(max(a, b) for a, b in zip(denominators(e), denominators(full)))
            base = merit(e, scales)
            alpha, accepted, trial = 1.0, False, full
            for halving in range(MAX_HALVINGS + 1):
                if halving:
                    trial = evaluate(*apply(u, p, H, delta, alpha), u_old, H_old, dt)
                if merit(trial, scales) <= (1.0 - ARMIJO * alpha) * base:
                    accepted = True
                    break
                alpha *= 0.5
            if not accepted:
                if rounding_stop(energy, RESIDUAL_TARGET, r <= FLOOR_TARGET and at_floor(e), last=True) is not None \
                        and flow <= FLOW_TOLERANCE:
                    if not balanced(e, H, u, H_old, dt):
                        imbalance, bound = balance(e, H, u)
                        raise MeltingConvectionConvergenceError(
                            i, time=times[i], history=history,
                            reason=f"the residual reached its rounding floor ({r:.3g}) but the step's heat balance "
                                   f"{imbalance:.3g} is outside {BALANCE_TOLERANCE:g} of its bound {bound:.6g}")
                    break                      # at the rounding floor: no descent left
                relaxing = RELAXATION_STEPS    # globalize: a few relaxation steps, then Newton again
                iterations -= 1
                history.append((r, r_u, r_p))
                energy.append(r)
                continue
            u, p, H = apply(u, p, H, delta, alpha)
            e = trial
            r_new, r_u, r_p = norms(e)
            flow = max(r_u, r_p)
            history.append((r_new, r_u, r_p))
            energy.append(r_new)
            record(i, iterations, "newton", e, H, history[-1], alpha)
            stop = rounding_stop(energy, RESIDUAL_TARGET, r_new <= FLOOR_TARGET and at_floor(e))
            r = r_new
            if stop is not None and flow <= FLOW_TOLERANCE and balanced(e, H, u, H_old, dt):
                break
        if r > FLOOR_TARGET or flow > FLOW_TOLERANCE:
            raise MeltingConvectionConvergenceError(i, time=times[i], history=history,
                                                    reason="residual above 1e-8 (energy) or 1e-10 (flow)")
        return u, p, H, e, iterations, history

    H = law.enthalpy(T0)
    u = np.zeros(n_u)
    p = np.zeros(n)
    Nt = len(times)
    keep = dict(T=[law.temperature(H)[0]], H=[H.copy()], f=[law.liquid_fraction(H)], d=[d0], u=[u.copy()], p=[],
                reaction=[], residual=[], storage=[], G=[], C=[], adv=[], its=[], res=[], mom=[], cont=[])
    first = 1
    if checkpoint is not None:
        path, every, *segments_out = checkpoint
        every = int(every)
        if every < 1:
            raise ValueError(f"checkpoint every must be >= 1, got {every!r}")
        run = _run_fingerprint((times, T0, mesh.nodes, tri, fixed, d0), n_u, (
            k, c, latent, Ts, Tl, rho, mu, beta, t_ref, tuple(g), darcy_c, darcy_b, stabilization,
            tuple(sorted(inject)), check_balance, wall_velocity is None, float(source),
            repr(inward_heat_flux), repr(convection)))
        saved = _load_checkpoint(path, run)
        earlier = []
        if saved is not None:
            first, u, p, H, keep = saved["next"], saved["u"], saved["p"], saved["H"], saved["keep"]
            earlier = list(saved["segments"])
        segment = dict(first_step=first, last_step=first - 1, machine=_machine(), wall_s=0.0)
        segment_start = _time.perf_counter()
    for i in range(first, Nt):
        dt = times[i] - times[i - 1]
        u_old, H_old = u.copy(), H.copy()
        d = boundary_values(times[i], i)
        u, p, H, e, iterations, history = step(i, u_old, p, H_old, d)
        if check_balance:
            imbalance, bound = balance(e, H, u)
            if not balanced(e, H, u, H_old, dt):
                raise MeltingConvectionConvergenceError(i, time=times[i], history=history,
                                                        reason=f"heat balance {imbalance:.3g} outside "
                                                               f"{BALANCE_TOLERANCE:g} of {bound:.6g}")
        R = e["R_H"]
        reaction = np.zeros(n)
        reaction[fixed] = R[fixed]
        keep["T"].append(law.temperature(H)[0])
        keep["H"].append(H.copy())
        keep["f"].append(law.liquid_fraction(H))
        keep["d"].append(d)
        keep["u"].append(u.copy())
        keep["p"].append(p - (fl.mean @ p) / fl.mean.sum())
        keep["reaction"].append(reaction)
        keep["residual"].append(R)
        keep["storage"].append(e["storage"])
        keep["G"].append(G.copy())
        keep["C"].append(e["conv"] if e["conv"] is not None else np.zeros(n))
        keep["adv"].append(e["adv"])
        keep["its"].append(iterations)
        keep["res"].append(tuple(h[0] for h in history))
        keep["mom"].append(tuple(h[1] for h in history))
        keep["cont"].append(tuple(h[2] for h in history))
        if checkpoint is not None and i % every == 0 and i < Nt - 1:
            segment.update(last_step=i, wall_s=_time.perf_counter() - segment_start)
            _save_checkpoint(path, dict(run=run, next=i + 1, u=u, p=p, H=H, keep=keep, segments=earlier + [segment]))
    if checkpoint is not None:
        segment.update(last_step=Nt - 1, wall_s=_time.perf_counter() - segment_start)
        for out in segments_out:                     # the caller's list: every process's steps, machine and time
            out[:] = earlier + [segment]

    Hs = np.array(keep["H"])
    stored = np.array([float(np.sum(weights * h)) for h in Hs])
    fs = np.array(keep["f"])
    p_ = mesh.nodes[tri]
    bb = np.roll(p_[:, :, 1], -1, axis=1) - np.roll(p_[:, :, 1], 1, axis=1)
    cc = np.roll(p_[:, :, 0], 1, axis=1) - np.roll(p_[:, :, 0], -1, axis=1)
    area = mesh.areas()
    flux = []
    for h in Hs:
        kir = law.kirchhoff(h)[0][tri]
        flux.append(-np.stack([(bb * kir).sum(axis=1), (cc * kir).sum(axis=1)], axis=1) / (2.0 * area)[:, None])
    velocity = np.array([np.stack([v[:n2], v[n2:]], axis=1) for v in keep["u"]])
    speeds = []
    for f, v in zip(fs, velocity):
        solid_triangle = np.all(f[tri] <= SOLID_FRACTION, axis=1)
        touched = np.zeros(n2, dtype=bool)
        touched[cells[~solid_triangle].ravel()] = True
        nodes = np.flatnonzero(~touched)
        speeds.append(float(np.max(np.linalg.norm(v[nodes], axis=1))) if len(nodes) else 0.0)
    empty = np.zeros((0, n))
    stack = lambda key: np.array(keep[key]) if keep[key] else empty   # noqa: E731
    return MeltingConvectionResult(
        time=times, temperature=np.array(keep["T"]), liquid_fraction=fs, volumetric_enthalpy=Hs,
        heat_flux=np.array(flux), generated_heat_rate_per_depth=np.tile(F, (Nt, 1)),
        reaction_heat_rate_per_depth=stack("reaction"), residual_heat_rate_per_depth=stack("residual"),
        heat_storage_rate_per_depth=stack("storage"), stored_heat_per_depth=stored, prescribed_node_ids=fixed,
        prescribed_temperature=np.array(keep["d"]).reshape(Nt, len(fixed)), node_coordinates=mesh.nodes.copy(),
        triangles=tri.copy(), thermal_conductivity={"solid": k[0], "liquid": k[1]},
        volumetric_heat_capacity={"solid": c[0], "liquid": c[1]}, volumetric_latent_heat=latent,
        solidus_temperature=Ts, liquidus_temperature=Tl, iteration_count=np.array(keep["its"], dtype=int),
        newton_residuals=tuple(keep["res"]), advective_heat_rate_per_depth=stack("adv"), velocity=velocity,
        velocity_edges=fl.space.edges.copy(), pressure=stack("p"), melted_area=fs @ weights,
        max_solid_speed=np.array(speeds), momentum_residuals=tuple(keep["mom"]),
        continuity_residuals=tuple(keep["cont"]),
        outward_prescribed_heat_rate_per_depth=stack("G") if natural else None,
        outward_convective_heat_rate_per_depth=stack("C") if natural else None)
