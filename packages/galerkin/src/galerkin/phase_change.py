# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Solid-liquid phase change by the enthalpy method on a fixed SI P1 triangle mesh.

Explicit submodule only. See docs/packages/galerkin/phase_change.md.

The unknown is the nodal volumetric enthalpy H (J/m^3, zero for the solid at the
solidus temperature). Temperature T(H), the Kirchhoff variable u(H) = integral of k dT
from the solidus temperature, and the liquid fraction f(H) are piecewise functions of
H; on an isothermal plateau (solidus = liquidus) T and u are constant while H crosses
the latent heat. Each backward-Euler step solves

    M (H - H_old)/dt + K1 u(H) + Hc T(H) - B + G - F = 0

by a semismooth Newton method with a backtracking line search, K1 the P1 stiffness of
k = 1 (K1 u is evaluated edge by edge: one flux K1_ij (u_j - u_i) per edge, used with
both signs, so each pair cancels exactly), M the lumped (default) or consistent P1 mass of
density 1, Hc the convection edge mass, B its ambient load, G the outward prescribed
flux load and F the source load. Dirichlet nodes hold H = H(T_D). Cartesian (planar) only, constant boundary data and
source, no region tables; 1D problems are solved on a one-cell strip.
"""
from dataclasses import dataclass, fields
from numbers import Integral
from types import MappingProxyType
from collections.abc import Mapping

import numpy as np
from scipy.sparse import coo_array, diags_array
from scipy.sparse.linalg import splu

from .mesh import Mesh
from ._heat_balance import CONVECTION_ROUNDING, balance_accepted, within_convective_rounding  # noqa: F401
from .core import kernels
from .core.boundary import scalar_boundary_geometry
from ._phase_change_regions import STALL_ROUNDING, refuse_unresolved_drive
from ._rounding_floor import at_rounding, floored_ratio, rounding_stop
from ._public import ResultSurface, refuse_text

__all__ = ["PhaseChangeConvergenceError", "PhaseChangeHeatResult", "PhaseChangeRegionsHeatResult",
           "solve_phase_change_heat", "solve_phase_change_heat_regions"]

#: Newton limits (module constants, not arguments): iterations, line-search halvings,
#: normalized residual target and the rounding-floor test. A step may take MAX_ITERATIONS +
#: ITERATIONS_PER_NODE x (free nodes) iterations: near an isothermal front the line search accepts
#: very short steps and the residual falls slowly but steadily, and the iterations a step needs grow
#: with the mesh (measured: up to 5.3 per free node, 2890 in one step of a 400-cell ice strip).
MAX_ITERATIONS = 1000
ITERATIONS_PER_NODE = 8
MAX_HALVINGS = 20
RESIDUAL_TARGET = 1e-12
FLOOR_TARGET = 1e-8
#: the per-step heat balance the solve itself checks before accepting a step
BALANCE_TOLERANCE = 1e-10
#: the convection term's own cancellation: its rate h (T - T_amb) is formed from terms of size h A |T|, which round at
#: about eps h A |T| however small the net rates are; a step's imbalance within this many eps of those terms is the
#: rounding of the convection term itself (a body at its ambient temperature), not a lost heat. CONVECTION_ROUNDING (4)
#: and the test are shared with the transient heat solve (galerkin._heat_balance.within_convective_rounding).


def _balance_kept(imbalance, throughput, nodal_scale_sum, convective_level, tolerance):
    """A step's heat balance holds: the heat solves' rule (``_heat_balance.balance_accepted``: tolerance x the summed
    rates plus 4 eps x the nodal scale, at most 1e-6 of the rates), or |imbalance| <= CONVECTION_ROUNDING eps x
    ``convective_level`` (the convection term's own summands, h A |T| and its ambient load; 0 without convection).
    The second is not capped by the rates: a body at its ambient temperature has net rates of rounding size."""
    if balance_accepted(imbalance, throughput, nodal_scale_sum, tolerance):
        return True
    return within_convective_rounding(imbalance, convective_level)
#: relaxation steps taken when the Newton line search finds no descent (counted as iterations)
RELAXATION_STEPS = 5

_PHASES = ("solid", "liquid")


class PhaseChangeConvergenceError(ValueError):
    """A backward-Euler step whose Newton iteration did not converge; no partial result.

    ``time_index`` is the index of the step's end time in the requested times, ``time``
    that time in s and ``history`` the normalized free residuals of the iterations.
    """

    def __init__(self, time_index, *, time, history, reason):
        refuse_text("time", time)
        self.time_index = int(time_index)
        self.time = float(time)
        self.history = tuple(float(r) for r in history)
        self.reason = str(reason)
        super().__init__(f"phase change step to time index {self.time_index} (time={self.time!r}) did not "
                         f"converge: {self.reason}; normalized residuals {list(self.history)}")


def _positive(value, name):
    if isinstance(value, bool) or not isinstance(value, (Integral, float, np.floating, np.integer)):
        raise ValueError(f"{name} must be a finite real number, got {value!r}")
    value = float(value)
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and > 0, got {value!r}")
    return value


def _real(value, name):
    if isinstance(value, bool) or not isinstance(value, (Integral, float, np.floating, np.integer)):
        raise ValueError(f"{name} must be a finite real number, got {value!r}")
    value = float(value)
    if not np.isfinite(value):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return value


def _phases(value, name):
    """(solid, liquid) from a positive scalar or {"solid": x, "liquid": y}."""
    if isinstance(value, Mapping):
        keys = set(value)
        if keys != set(_PHASES):
            raise ValueError(f"{name} as a mapping must have exactly the keys 'solid' and 'liquid', got {sorted(map(str, keys))}")
        return tuple(_positive(value[p], f"{name}[{p!r}]") for p in _PHASES)
    v = _positive(value, name)
    return v, v


class _Material:
    """The piecewise enthalpy, temperature, Kirchhoff and liquid-fraction laws."""

    def __init__(self, k, c, latent, solidus, liquidus):
        self.ks, self.kl = k
        self.cs, self.cl = c
        self.L = latent
        self.Ts, self.Tl = solidus, liquidus
        self.width = liquidus - solidus
        self.cm = 0.5 * (self.cs + self.cl)
        self.Hl = self.cm * self.width + latent          # enthalpy at the liquidus
        self.mushy_capacity = self.cm + (latent / self.width if self.width > 0 else np.inf)
        self.ul = 0.5 * (self.ks + self.kl) * self.width  # Kirchhoff value at the liquidus

    def enthalpy(self, T):
        T = np.asarray(T, dtype=float)
        H = np.where(T <= self.Ts, self.cs * (T - self.Ts), self.Hl + self.cl * (T - self.Tl))
        if self.width > 0:
            mushy = (T > self.Ts) & (T < self.Tl)
            H = np.where(mushy, self.mushy_capacity * (T - self.Ts), H)
        return H

    def _zones(self, H, side=None):
        """Solid, liquid and mushy masks; ``side`` > 0 puts a node exactly at a kink on its upper side."""
        if side is None:
            solid = H <= 0.0
            liquid = H >= self.Hl
        else:
            up = side > 0
            solid = (H < 0.0) | ((H == 0.0) & ~up)
            liquid = (H > self.Hl) | ((H == self.Hl) & up)
            if self.Hl == 0.0:       # no mushy interval: a kink node is solid or liquid by its side
                solid = (H < 0.0) | ((H == 0.0) & ~up)
                liquid = ~solid
        return solid, liquid, ~(solid | liquid)

    def temperature(self, H, side=None):
        """T(H) and dT/dH (without ``side``: the solid side at H = 0, the liquid side at H = Hl)."""
        solid, liquid, mushy = self._zones(H, side)
        T = np.where(solid, self.Ts + H / self.cs, self.Tl + (H - self.Hl) / self.cl)
        dT = np.where(solid, 1.0 / self.cs, 1.0 / self.cl)
        if self.width > 0:
            T = np.where(mushy, self.Ts + H / self.mushy_capacity, T)
            dT = np.where(mushy, 1.0 / self.mushy_capacity, dT)
        else:
            T = np.where(mushy, self.Ts, T)
            dT = np.where(mushy, 0.0, dT)
        return T, dT

    def kirchhoff(self, H, side=None):
        """u(H) = integral of k dT from the solidus and du/dH (one-sided at a kink, see ``_zones``)."""
        T, dT = self.temperature(H, side)
        solid, liquid, mushy = self._zones(H, side)
        u = np.where(solid, self.ks * (T - self.Ts), self.ul + self.kl * (T - self.Tl))
        k = np.where(solid, self.ks, self.kl)
        if self.width > 0:
            theta = T - self.Ts
            slope = (self.kl - self.ks) / self.width
            u = np.where(mushy, self.ks * theta + 0.5 * slope * theta**2, u)
            k = np.where(mushy, self.ks + slope * theta, k)
        return u, k * dT

    def at_kink(self, H):
        return (H == 0.0) | (H == self.Hl)

    @property
    def max_slope(self):
        """An upper bound of du/dH: max k / min capacity over the zones."""
        return max(self.ks, self.kl) / min(self.cs, self.cl, self.mushy_capacity)

    def liquid_fraction(self, H):
        solid, liquid, mushy = self._zones(H)
        if self.width > 0:
            T, _ = self.temperature(H)
            f = (T - self.Ts) / self.width
        else:
            f = H / self.L if self.L > 0 else np.zeros_like(H)
        return np.clip(np.where(solid, 0.0, np.where(liquid, 1.0, f)), 0.0, 1.0)


@dataclass(frozen=True, eq=False)
class PhaseChangeHeatResult(ResultSurface):
    """A planar phase-change history: nodal rates in W and heat in J per metre of depth.

    time (Nt,) s; temperature, liquid_fraction and volumetric_enthalpy (Nt,N) in K, 1 and
    J/m^3 (enthalpy zero for the solid at the solidus temperature); heat_flux (Nt,M,2)
    W/m^2, -grad of the P1 Kirchhoff interpolant on each triangle; stored_heat_per_depth
    (Nt,) J/m, the mass-weighted enthalpy sum; generated (Nt,N) and the step rates (Nt-1,N)
    in W/m: reaction (at fixed nodes, positive injects), residual, heat storage
    M (H_n - H_n-1)/dt, outward prescribed G and outward convective Hc T - B (None without
    inward_heat_flux or convection). Per step, storage = generated + reaction - G - C
    summed over the nodes. iteration_count (Nt-1,) Newton corrections per step and
    newton_residuals their normalized free residuals. The material constants are kept
    as given (k and c as {"solid", "liquid"} copies).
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
        "iteration_count": "1", "outward_prescribed_heat_rate_per_depth": "W/m",
        "outward_convective_heat_rate_per_depth": "W/m"})

    def __post_init__(self):
        integer = {"prescribed_node_ids", "triangles", "iteration_count"}
        for f in fields(self):
            value = getattr(self, f.name)
            if isinstance(value, np.ndarray):
                copy = np.array(value, dtype="<i8" if f.name in integer else "<f8", copy=True)
                copy.flags.writeable = False
                object.__setattr__(self, f.name, copy)


def _assemble(mesh, rows_cols_values, n):
    rows, cols, values = rows_cols_values
    return coo_array((values, (rows, cols)), shape=(n, n)).tocsr()


def _element_system(mesh, lumped):
    """K1 (stiffness of k = 1) and M (density 1, lumped or consistent) as CSR, and the lumped weights."""
    n, tri = mesh.num_nodes, mesh.triangles
    rows = np.repeat(tri, 3, axis=1).ravel()
    cols = np.tile(tri, (1, 3)).ravel()
    K1 = _assemble(mesh, (rows, cols, kernels.p1_stiffness(mesh, 1.0).ravel()), n)
    weights = np.zeros(n)
    np.add.at(weights, tri.ravel(), np.repeat(mesh.areas() / 3.0, 3))
    if lumped:
        M = diags_array(weights).tocsr()
    else:
        M = _assemble(mesh, (rows, cols, kernels.p1_mass(mesh, 1.0).ravel()), n)
    return K1, M, weights


def _edge_form(K1, n):
    """K1 with each diagonal set to minus its row's off-diagonal sum, and its upper edges (i, j, K1_ij).

    The conduction residual is then sum over edges of K1_ij (u_j - u_i), added to row i and subtracted
    from row j: the same as K1 u in exact arithmetic. Each pair of fluxes cancels exactly; only the
    additions into a row round, so the node sum is of the order of eps x sum |f_ij|, which depends on
    differences of u rather than u. With u near k x 10 K, K1 u lost about 1e-11 of a step's
    heat to rounding; the edge form keeps it near 1e-13.
    """
    c = K1.tocoo()
    off = c.row != c.col
    rows, cols, values = c.row[off], c.col[off], c.data[off]
    offsum = np.bincount(rows, weights=values, minlength=n)
    zero_sum = (coo_array((values, (rows, cols)), shape=(n, n)) + diags_array(-offsum)).tocsr()
    upper = rows < cols
    return zero_sum, (rows[upper], cols[upper], values[upper])


def _edge_conduction_size(edges, u, n):
    """sum over edges of |K1_ij| |u_j - u_i| per row: the size of the conduction term from differences of u."""
    i, j, w = edges
    flux = np.abs(w * (u[j] - u[i]))
    return np.bincount(i, weights=flux, minlength=n) + np.bincount(j, weights=flux, minlength=n)


def _edge_conduction(edges, u, n):
    """sum over edges of K1_ij (u_j - u_i), into row i with + and row j with -."""
    i, j, w = edges
    flux = w * (u[j] - u[i])
    return np.bincount(i, weights=flux, minlength=n) - np.bincount(j, weights=flux, minlength=n)


def _edges(mesh, tag, name):
    if not isinstance(tag, str) or tag not in mesh.boundary_edges:
        raise ValueError(f"{name}: unknown boundary_edges tag {tag!r}; this mesh carries {sorted(mesh.boundary_edges)}")
    edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
    if len(edges) == 0:
        raise ValueError(f"{name}: tag {tag!r} holds no edges")
    length = np.linalg.norm(mesh.nodes[edges[:, 1]] - mesh.nodes[edges[:, 0]], axis=1)
    return edges, length


def _boundary(mesh, inward_heat_flux, convection):
    """Outward flux load G, convection edge mass Hc and ambient load B (exact for constant data)."""
    n = mesh.num_nodes
    G, B = np.zeros(n), np.zeros(n)
    rows, cols, values = [], [], []
    for name, data in (("inward_heat_flux", inward_heat_flux), ("convection", convection)):
        if data is not None and not isinstance(data, Mapping):
            raise ValueError(f"{name} must map boundary_edges tags to constant values")
    for tag, q_in in (inward_heat_flux or {}).items():
        edges, length = _edges(mesh, tag, "inward_heat_flux")
        g = 0.0 - _real(q_in, f"inward_heat_flux[{tag!r}]")
        np.add.at(G, edges.ravel(), np.repeat(g * length / 2.0, 2))
    for tag, pair in (convection or {}).items():
        edges, length = _edges(mesh, tag, "convection")
        if not isinstance(pair, (tuple, list)) or len(pair) != 2:
            raise ValueError(f"convection[{tag!r}] must be (h, ambient temperature)")
        h = _real(pair[0], f"convection[{tag!r}] h")
        if h < 0:
            raise ValueError(f"convection[{tag!r}] h must be >= 0, got {h!r}")
        ambient = _real(pair[1], f"convection[{tag!r}] ambient temperature")
        np.add.at(B, edges.ravel(), np.repeat(h * ambient * length / 2.0, 2))
        local = (h * length / 6.0)[:, None, None] * np.array([[2.0, 1.0], [1.0, 2.0]])
        rows.append(np.repeat(edges, 2, axis=1).ravel())
        cols.append(np.tile(edges, (1, 2)).ravel())
        values.append(local.ravel())
    Hc = None
    if values:
        Hc = coo_array((np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)).tocsr()
    return G, Hc, B


def _dirichlet(prescribed_temperature, n):
    if not isinstance(prescribed_temperature, Mapping):
        raise ValueError("prescribed_temperature must map node indices to K values or callback(time)")
    out = {}
    for node, value in prescribed_temperature.items():
        if isinstance(node, bool) or not isinstance(node, (Integral, np.integer)) or not 0 <= int(node) < n:
            raise ValueError(f"prescribed_temperature: node index {node!r} is not an integer in [0, {n})")
        if not callable(value):
            value = _real(value, f"prescribed_temperature[{node}]")
        out[int(node)] = value
    return dict(sorted(out.items()))


def _sample(dirichlet, t):
    values = []
    for node, value in dirichlet.items():
        if callable(value):
            refuse_text(f"prescribed_temperature[{node}](time)", v := value(t))
            value = _real(v, f"prescribed_temperature[{node}](time)")
        values.append(value)
    return np.array(values, dtype=float)


def solve_phase_change_heat(mesh, *, thermal_conductivity, volumetric_heat_capacity, volumetric_latent_heat,
                            solidus_temperature, liquidus_temperature, time, initial_temperature,
                            prescribed_temperature, heat_source_density=None, inward_heat_flux=None,
                            convection=None, lumped_mass=True):
    """Transient heat conduction with solid-liquid phase change (enthalpy method), backward Euler, SI.

    thermal_conductivity k > 0 W/(m K) and volumetric_heat_capacity c > 0 J/(m^3 K): a scalar
    (both phases) or {"solid": value, "liquid": value}; in the mushy range k varies
    linearly in T and the capacity is the mean of the two. volumetric_latent_heat L >= 0
    J/m^3, released linearly in T between solidus_temperature and liquidus_temperature
    (K, solidus <= liquidus; equal values are an isothermal change). time: increasing
    seconds, at least two; initial_temperature (N,) K (a node exactly at an isothermal
    melting temperature starts solid). prescribed_temperature: node -> K or callback(time);
    with an isothermal change a prescribed value equal to the melting temperature is
    refused. heat_source_density: None or a constant W/m^3; inward_heat_flux {tag: q_in}
    W/m^2 (positive enters) and convection {tag: (h, ambient)} constants on
    mesh.boundary_edges tags; other boundaries are insulated. lumped_mass (default True)
    lumps the storage term; False uses the consistent mass, which oscillates at a sharp
    front. A step that does not converge raises PhaseChangeConvergenceError.
    See docs/packages/galerkin/phase_change.md.
    """
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity),
                        ("volumetric_latent_heat", volumetric_latent_heat),
                        ("solidus_temperature", solidus_temperature),
                        ("liquidus_temperature", liquidus_temperature), ("time", time),
                        ("initial_temperature", initial_temperature),
                        ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    if not isinstance(lumped_mass, bool):
        raise ValueError("lumped_mass must be True or False")
    k = _phases(thermal_conductivity, "thermal_conductivity")
    c = _phases(volumetric_heat_capacity, "volumetric_heat_capacity")
    latent = _real(volumetric_latent_heat, "volumetric_latent_heat")
    if latent < 0:
        raise ValueError(f"volumetric_latent_heat must be >= 0, got {latent!r}")
    Ts = _real(solidus_temperature, "solidus_temperature")
    Tl = _real(liquidus_temperature, "liquidus_temperature")
    if Ts > Tl:
        raise ValueError(f"solidus_temperature {Ts!r} exceeds liquidus_temperature {Tl!r}")
    law = _Material(k, c, latent, Ts, Tl)

    times = np.array(time, dtype=float) if not isinstance(time, (str, bytes)) else None
    if times is None or times.ndim != 1 or len(times) < 2 or not np.all(np.isfinite(times)) \
            or np.any(times < 0) or np.any(np.diff(times) <= 0):
        raise ValueError("time must be a 1D array of at least two finite, nonnegative, strictly increasing seconds")
    n = mesh.num_nodes
    T0 = np.array(initial_temperature, dtype=float)
    if T0.shape != (n,) or not np.all(np.isfinite(T0)):
        raise ValueError(f"initial_temperature must be finite with shape ({n},)")
    source = 0.0 if heat_source_density is None else _real(heat_source_density, "heat_source_density")

    dirichlet = _dirichlet(prescribed_temperature, n)
    fixed = np.array(list(dirichlet), dtype=int)
    free = np.setdiff1d(np.arange(n), fixed)
    K1, M, weights = _element_system(mesh, lumped_mass)
    K1, edges = _edge_form(K1, n)
    G, Hc, B = _boundary(mesh, inward_heat_flux, convection)
    # every selected edge is validated as transient heat validates it: an edge listed twice (in one tag, reversed,
    # or in two tags) would otherwise be loaded twice, and an interior edge or a flux on a fully prescribed edge
    # is no exterior natural condition
    scalar_boundary_geometry(mesh, mesh.nodes, mesh.triangles, dirichlet, inward_heat_flux, convection)
    natural = bool(inward_heat_flux) or bool(convection)
    F = source * weights            # integral of Q N_i for a constant Q (exact)

    def boundary_values(t, index):
        d = _sample(dirichlet, t)
        if latent > 0 and law.width == 0 and np.any(d == Ts):
            raise ValueError(f"a prescribed temperature at time index {index} equals the isothermal melting "
                             f"temperature {Ts!r}: its enthalpy is not determined")
        return d

    d0 = boundary_values(times[0], 0)
    if len(fixed):
        gap, rounding = np.abs(T0[fixed] - d0), 32 * np.finfo(float).eps
        given = np.maximum(np.abs(T0[fixed]), np.abs(d0))
        # near 0 a temperature is compared to 1 K, or to the problem's largest temperature where that is smaller
        if np.any(gap > rounding * given) and np.any(gap > rounding * np.maximum(given, min(1.0, max(
                abs(Ts), abs(Tl), np.max(np.abs(T0)), *(np.max(np.abs(_sample(dirichlet, t))) for t in times))))):
            raise ValueError("initial_temperature disagrees with the prescribed temperature at time[0]")
    if not inward_heat_flux and not source:
        refuse_unresolved_drive([T0, [Ts, Tl], *(_sample(dirichlet, t) for t in times),
                                 [float(pair[1]) for pair in (convection or {}).values()]])
    H = law.enthalpy(T0)

    abs_K1 = abs(K1)
    abs_M = abs(M)
    abs_Hc = abs(Hc) if Hc is not None else None
    B0 = B - Hc @ np.full(n, T0[0]) if Hc is not None else None

    def residual(H, H_old, dt, side=None):
        u, du = law.kirchhoff(H, side)
        T, dT = law.temperature(H, side)
        storage = M @ (H - H_old) / dt
        # conduction acts on differences by its edges; convection takes a common temperature out first, or it would
        # round at the size of the absolute temperature
        R = storage + _edge_conduction(edges, u, n) + G - F
        scale = abs_M @ np.abs(H - H_old) / dt + abs_K1 @ np.abs(u) + np.abs(G) + np.abs(F)
        # Newton's target is measured against the terms as they drive the step: conduction by differences of u,
        # convection from the common temperature (``target``); the terms at the absolute level (``scale``) set
        # only the rounding floor (galerkin._rounding_floor). Measured against h |T| at 300 K, a drive of 1e-4 K
        # met the target long before it was solved (a liquid fraction off by 3e-2)
        target = abs_M @ np.abs(H - H_old) / dt + _edge_conduction_size(edges, u, n) + np.abs(G) + np.abs(F)
        conv = None
        if Hc is not None:
            conv = Hc @ (T - T0[0]) - B0
            R = R + conv
            scale = scale + abs_Hc @ np.abs(T) + np.abs(B)
            target = target + abs_Hc @ np.abs(T - T0[0]) + np.abs(B0)
        # the floor's absolute terms also hold the enthalpies themselves (they round, not their difference), as the
        # balance's rounding does
        return R, (scale, target, scale + abs_M @ (np.abs(H) + np.abs(H_old)) / dt), storage, conv, du, dT

    def normalized(R, scales):
        """max|R| over the free rows' driving scale, floored at the rounding of their terms at the absolute level."""
        if len(free) == 0:
            return 0.0
        _scale, target, absolute = scales
        return floored_ratio(R[free], target[free], absolute[free], RESIDUAL_TARGET)

    def at_floor(R, scales):
        """Whether the free rows' residual is rounding of their terms at the absolute level: only there may a step
        stop at FLOOR_TARGET instead of RESIDUAL_TARGET (a slow but real descent is not a floor)."""
        if len(free) == 0 or at_rounding(R[free], scales[2][free], STALL_ROUNDING):
            return True
        # or the residual is small against the terms as they drive the step (not only against the floor)
        return float(np.max(np.abs(R[free]))) <= FLOOR_TARGET * max(float(np.max(scales[1][free])), float(np.finfo(float).tiny))

    def newton_direction(H, H_old, dt, R):
        """The semismooth Newton step; a node exactly at a kink takes the side the step moves it to."""
        side = -np.sign(R)
        for _ in range(3):
            _, _, _, _, du, dT = residual(H, H_old, dt, side)
            J = M / dt + K1 @ diags_array(du)
            if Hc is not None:
                J = J + Hc @ diags_array(dT)
            delta = np.zeros(n)
            delta[free] = splu(J.tocsc()[free][:, free].tocsc()).solve(-R[free])
            kink = law.at_kink(H) & (delta != 0)
            wrong = kink & (np.sign(delta) != side)
            if not wrong.any():
                break
            side = np.where(wrong, np.sign(delta), side)
        return delta

    def relax(H, H_old, dt, R):
        """One step of the globally convergent linear relaxation (M/dt + mu K1) dH = -R, mu >= max du/dH."""
        J = M / dt + law.max_slope * K1
        if Hc is not None:
            J = J + Hc * max(1.0 / min(law.cs, law.cl), 1.0 / law.mushy_capacity)
        delta = np.zeros(n)
        delta[free] = splu(J.tocsc()[free][:, free].tocsc()).solve(-R[free])
        return delta

    def balance(R, scale, storage, conv):
        """(imbalance, bound) of a step: storage - (generated + reaction - outward flux - outward convection)
        against the summed absolute rates plus a rounding floor of the conduction term."""
        out_c = conv if conv is not None else np.zeros(n)
        reaction = R[fixed].sum() if len(fixed) else 0.0
        imbalance = storage.sum() - (F.sum() + reaction - G.sum() - out_c.sum())
        bound = (np.abs(storage).sum() + np.abs(F).sum() + (np.abs(R[fixed]).sum() if len(fixed) else 0.0)
                 + np.abs(G).sum() + np.abs(out_c).sum())
        return float(imbalance), float(bound)

    def rounding(scale, H, H_old, dt):
        """Each node's rounding scale of the balance: the residual's scale, and the enthalpies themselves (they round,
        not their difference)."""
        return scale + abs_M @ (np.abs(H) + np.abs(H_old)) / dt

    def kept(imbalance, bound, scale, H, H_old, dt):
        """The rule of the other heat solves (1e-10 of the rates plus the rounding of the sum, at most 1e-6 of them),
        or an imbalance within CONVECTION_ROUNDING eps of the convection term's own summands, uncapped: h A |T| and
        the ambient load, which cancel to a net rate of rounding size when the body is at its ambient temperature.
        |T| counts the law's reference temperatures too: T is recovered from an H that counts from the solidus, so it
        is known to eps of those."""
        level = 0.0
        if Hc is not None:
            T = law.temperature(H)[0]
            level = float((abs_Hc @ (np.abs(T) + abs(float(T0[0])) + abs(law.Ts) + abs(law.Tl)) + np.abs(B)).sum())
        return _balance_kept(imbalance, bound, rounding(scale[0], H, H_old, dt).sum(), level, BALANCE_TOLERANCE)

    def level_out(H, H_old, dt, R, scale, storage, conv):
        """The step's state shifted by one temperature on every free node so that its summed imbalance vanishes, or
        None. At its ambient a body with a small h L/k keeps a uniform error that its rows cannot see: they round at
        eps k |T - T_s| per edge (the Kirchhoff variable counts from the solidus), above the error's own part of each
        row, while the edge terms cancel exactly in the sum. The shift is found by a secant through a probe of 1e-6
        K and is kept only if the shifted rows still round at their floor (``at_floor``, at most FLOOR_TARGET): it
        is then a solution of the rows as good as before, whose sum now balances."""
        imbalance, _ = balance(R, scale, storage, conv)
        _, dT = law.temperature(H)
        unit = np.zeros(n)
        unit[free] = 1.0 / dT[free]                    # the enthalpy of 1 K
        probe = 1e-6
        R1, scale1, storage1, conv1, *_ = residual(H + probe * unit, H_old, dt)
        moved, _ = balance(R1, scale1, storage1, conv1)
        if not np.isfinite(moved) or moved == imbalance:
            return None
        shifted = H - imbalance * probe / (moved - imbalance) * unit
        R2, scale2, storage2, conv2, *_ = residual(shifted, H_old, dt)
        if not (normalized(R2, scale2) <= FLOOR_TARGET and at_floor(R2, scale2)):
            return None
        return shifted, R2, scale2, storage2, conv2

    def balanced(R, scale, storage, conv, H, H_old, dt):
        imbalance, bound = balance(R, scale, storage, conv)
        return kept(imbalance, bound, scale, H, H_old, dt)

    def unbalanced(i, R, scale, storage, conv, r, norms):
        imbalance, bound = balance(R, scale, storage, conv)
        raise PhaseChangeConvergenceError(
            i, time=times[i], history=norms,
            reason=f"the residual reached its rounding floor ({float(r):.3g}) but the step's heat balance "
                   f"{imbalance:.3g} is outside {BALANCE_TOLERANCE:g} of its bound {bound:.6g}")

    def step(i, H_old, d):
        dt = times[i] - times[i - 1]
        H = H_old.copy()
        H[fixed] = law.enthalpy(d)
        R, scale, storage, conv, *_ = residual(H, H_old, dt)
        r = normalized(R, scale)
        norms, iterations, relaxing = [r], 0, 0
        cap = MAX_ITERATIONS + ITERATIONS_PER_NODE * len(free)
        # converged: the residual target AND the step's own heat balance (a step can meet the residual target with
        # its sum still outside the balance tolerance; it then iterates on). At least one iteration unless the
        # residual vanishes: the scale holds the conduction terms of the temperature itself, so a small source can
        # be below the target at the start
        while len(free) and (r > RESIDUAL_TARGET or (iterations == 0 and r > 0)
                             or not balanced(R, scale, storage, conv, H, H_old, dt)):
            if iterations >= cap:
                raise PhaseChangeConvergenceError(i, time=times[i], history=norms,
                                                  reason=f"{cap} iterations (normalized residual {float(r):.3g})")
            iterations += 1
            if relaxing:
                relaxing -= 1
                H = H + relax(H, H_old, dt, R)
                R, scale, storage, conv, *_ = residual(H, H_old, dt)
                r = normalized(R, scale)
                norms.append(r)
                continue
            delta = newton_direction(H, H_old, dt, R)
            base = float(np.linalg.norm(R[free]))
            alpha, accepted = 1.0, False
            for _ in range(MAX_HALVINGS + 1):
                trial = H + alpha * delta
                R_t, scale_t, storage_t, conv_t, *_ = residual(trial, H_old, dt)
                if np.linalg.norm(R_t[free]) <= (1.0 - 1e-4 * alpha) * base:
                    accepted = True
                    break
                alpha *= 0.5
            if not accepted:
                if rounding_stop(norms, RESIDUAL_TARGET, r <= FLOOR_TARGET and at_floor(R, scale), last=True) is not None:
                    if not balanced(R, scale, storage, conv, H, H_old, dt):
                        levelled = level_out(H, H_old, dt, R, scale, storage, conv)
                        if levelled is not None:
                            H, R, scale, storage, conv = levelled
                            r = normalized(R, scale)
                        if not balanced(R, scale, storage, conv, H, H_old, dt):
                            unbalanced(i, R, scale, storage, conv, r, norms)
                    break                      # at the rounding floor: no descent left
                relaxing = RELAXATION_STEPS    # globalize: a few relaxation steps, then Newton again
                iterations -= 1
                norms.append(r)
                continue
            r_new = normalized(R_t, scale_t)
            H, R, scale, storage, conv = trial, R_t, scale_t, storage_t, conv_t
            norms.append(r_new)
            # the floor accepts only a stalled iteration (galerkin._rounding_floor.rounding_stop): the residual at most
            # RESIDUAL_TARGET, or below FLOOR_TARGET at rounding of its terms and no longer halving
            stop = rounding_stop(norms, RESIDUAL_TARGET, r_new <= FLOOR_TARGET and at_floor(R_t, scale_t))
            r = r_new
            if stop is not None and balanced(R, scale, storage, conv, H, H_old, dt):
                break                          # stagnating at the rounding floor
        if r > FLOOR_TARGET:
            raise PhaseChangeConvergenceError(i, time=times[i], history=norms, reason="residual above 1e-8")
        return H, iterations, norms

    Nt = len(times)
    history = dict(T=[law.temperature(H)[0]], H=[H.copy()], f=[law.liquid_fraction(H)],
                   d=[d0], reaction=[], residual=[], storage=[], G=[], C=[], its=[], res=[])
    for i in range(1, Nt):
        dt = times[i] - times[i - 1]
        H_old = H.copy()
        d = boundary_values(times[i], i)
        H, iterations, norms = step(i, H_old, d)
        R, scale, storage, conv, _, _ = residual(H, H_old, dt)
        reaction = np.zeros(n)
        reaction[fixed] = R[fixed]
        gen = F
        out_c = conv if conv is not None else np.zeros(n)
        imbalance = storage.sum() - (gen.sum() + reaction.sum() - G.sum() - out_c.sum())
        bound = np.abs(storage).sum() + np.abs(gen).sum() + np.abs(reaction).sum() + np.abs(G).sum() + np.abs(out_c).sum()
        if not kept(imbalance, bound, scale, H, H_old, dt):
            raise PhaseChangeConvergenceError(i, time=times[i], history=norms,
                                              reason=f"heat balance {float(imbalance):.3g} outside "
                                                     f"{BALANCE_TOLERANCE:g} of {float(bound):.6g}")
        history["T"].append(law.temperature(H)[0])
        history["H"].append(H.copy())
        history["f"].append(law.liquid_fraction(H))
        history["d"].append(d)
        history["reaction"].append(reaction)
        history["residual"].append(R)
        history["storage"].append(storage)
        history["G"].append(G.copy())
        history["C"].append(out_c)
        history["its"].append(iterations)
        history["res"].append(tuple(norms))

    Hs = np.array(history["H"])
    stored = np.array([float(np.sum(M @ h)) for h in Hs])
    tri = mesh.triangles
    p = mesh.nodes[tri]
    b = np.roll(p[:, :, 1], -1, axis=1) - np.roll(p[:, :, 1], 1, axis=1)    # y_{i+1} - y_{i-1}
    cc = np.roll(p[:, :, 0], 1, axis=1) - np.roll(p[:, :, 0], -1, axis=1)   # x_{i-1} - x_{i+1}
    area = mesh.areas()
    flux = []
    for h in Hs:
        u = law.kirchhoff(h)[0][tri]
        flux.append(-np.stack([(b * u).sum(axis=1), (cc * u).sum(axis=1)], axis=1) / (2.0 * area)[:, None])
    empty = np.zeros((0, n))
    stack = lambda key: np.array(history[key]) if history[key] else empty   # noqa: E731
    return PhaseChangeHeatResult(
        time=times, temperature=np.array(history["T"]), liquid_fraction=np.array(history["f"]),
        volumetric_enthalpy=Hs, heat_flux=np.array(flux),
        generated_heat_rate_per_depth=np.tile(F, (Nt, 1)), reaction_heat_rate_per_depth=stack("reaction"),
        residual_heat_rate_per_depth=stack("residual"), heat_storage_rate_per_depth=stack("storage"),
        stored_heat_per_depth=stored, prescribed_node_ids=fixed,
        prescribed_temperature=np.array(history["d"]).reshape(Nt, len(fixed)),
        node_coordinates=mesh.nodes.copy(), triangles=tri.copy(),
        thermal_conductivity={"solid": k[0], "liquid": k[1]},
        volumetric_heat_capacity={"solid": c[0], "liquid": c[1]}, volumetric_latent_heat=latent,
        solidus_temperature=Ts, liquidus_temperature=Tl,
        iteration_count=np.array(history["its"], dtype=int), newton_residuals=tuple(history["res"]),
        outward_prescribed_heat_rate_per_depth=stack("G") if natural else None,
        outward_convective_heat_rate_per_depth=stack("C") if natural else None)


@dataclass(frozen=True, eq=False)
class PhaseChangeRegionsHeatResult(ResultSurface):
    """A planar phase-change history over several material regions (rates in W, heat in J, per metre of depth).

    As PhaseChangeHeatResult for the nodal fields; volumetric_enthalpy is the node's lumped mixture enthalpy
    (each region's H weighted by its share of the node's lumped weight), and liquid_fraction at a node shared
    by regions is their latent-heat-weighted mean (a mixture value). heat_flux (Nt,M,2) is -grad of each
    triangle's own region Kirchhoff interpolant. latent_heat_per_depth, sensible_heat_per_depth and
    melted_area are (Nt,R), one column per region in ``regions`` order (mesh.region_names): sum_i w_i^r L_r
    f_r,i, the region's stored heat minus that, and sum_i w_i^r f_r,i. ``regions`` keeps the material
    values as given, by region name.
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
    latent_heat_per_depth: np.ndarray
    sensible_heat_per_depth: np.ndarray
    melted_area: np.ndarray
    prescribed_node_ids: np.ndarray
    prescribed_temperature: np.ndarray
    node_coordinates: np.ndarray
    triangles: np.ndarray
    regions: dict
    iteration_count: np.ndarray
    newton_residuals: tuple
    outward_prescribed_heat_rate_per_depth: np.ndarray | None = None
    outward_convective_heat_rate_per_depth: np.ndarray | None = None

    BASIS = "planar"
    UNITS = MappingProxyType({
        "time": "s", "temperature": "K", "liquid_fraction": "1", "volumetric_enthalpy": "J/m^3",
        "heat_flux": "W/m^2", "generated_heat_rate_per_depth": "W/m", "reaction_heat_rate_per_depth": "W/m",
        "residual_heat_rate_per_depth": "W/m", "heat_storage_rate_per_depth": "W/m",
        "stored_heat_per_depth": "J/m", "latent_heat_per_depth": "J/m", "sensible_heat_per_depth": "J/m",
        "melted_area": "m^2", "prescribed_temperature": "K", "node_coordinates": "m", "iteration_count": "1",
        "outward_prescribed_heat_rate_per_depth": "W/m", "outward_convective_heat_rate_per_depth": "W/m"})

    def __post_init__(self):
        integer = {"prescribed_node_ids", "triangles", "iteration_count"}
        for f in fields(self):
            value = getattr(self, f.name)
            if isinstance(value, np.ndarray):
                copy = np.array(value, dtype="<i8" if f.name in integer else "<f8", copy=True)
                copy.flags.writeable = False
                object.__setattr__(self, f.name, copy)


def _frozen_material(spec):
    def freeze(v):
        if isinstance(v, Mapping):
            return MappingProxyType({k: freeze(x) for k, x in v.items()})
        if isinstance(v, (list, tuple, np.ndarray)):
            return tuple(float(x) for x in v)
        return v
    return freeze(spec)


def solve_phase_change_heat_regions(mesh, *, regions, time, initial_temperature, prescribed_temperature,
                                    heat_source_density=None, inward_heat_flux=None, convection=None, lumped_mass=True):
    """Transient heat conduction with solid-liquid phase change over several material regions, backward Euler, SI.

    regions: {region name: material} over mesh.region_names exactly (mesh.regions per triangle). A material
    takes thermal_conductivity and volumetric_heat_capacity (each a value, or {"solid", "liquid"} for a region
    with a melting range), and, for a region that melts, solidus_temperature and liquidus_temperature (K,
    equal for an isothermal change) with volumetric_latent_heat >= 0 (J/m^3). A region without them is inert:
    one phase, one c. A phase's thermal_conductivity may be a table {"temperature": [K...], "value": [W/(m K)...]},
    linear between strictly increasing points; a temperature outside it is refused, not extrapolated. In the
    mushy range k is linear in T between the solid value at the solidus and the liquid value at the liquidus.

    All regions meeting at a node share its temperature; the node's unknown is its lumped mixture enthalpy, and
    each region's conduction is evaluated on its own triangles from its Kirchhoff function (no contact
    resistance). lumped_mass=False is refused when a node shared by regions belongs to one with latent heat.
    initial_temperature is (N,) K, or {region name: K} with every region named: each node then starts at the
    mixture enthalpy of its regions' own initial temperatures (a shared node on an isothermal plateau can start
    partly melted); a region's value at its own isothermal melting temperature is refused, and every region that
    touches a prescribed node must start at the prescribed value. time, prescribed_temperature,
    heat_source_density (one constant over all regions),
    inward_heat_flux and convection are as in solve_phase_change_heat. Newton limits, stopping test and the
    step balance check are those of solve_phase_change_heat; a step that does not converge raises
    PhaseChangeConvergenceError. See docs/packages/galerkin/phase_change.md.
    """
    from . import _phase_change_regions as _regions
    for name, value in (("regions", regions), ("time", time), ("initial_temperature", initial_temperature),
                        ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    if not isinstance(lumped_mass, bool):
        raise ValueError("lumped_mass must be True or False")
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("solve_phase_change_heat_regions needs mesh.regions and mesh.region_names")
    if not isinstance(regions, Mapping):
        raise ValueError("regions must map each of mesh.region_names to its material values")
    names = list(mesh.region_names)
    missing = [n for n in names if n not in regions]
    unknown = [k for k in regions if k not in names]
    if missing or unknown:
        raise ValueError(f"regions must match mesh.region_names exactly; missing {missing}, unknown {unknown}")
    reg = np.asarray(mesh.regions)
    if reg.shape != (mesh.num_triangles,) or np.any(reg < 0) or np.any(reg >= len(names)):
        raise ValueError("mesh.regions must give one index into mesh.region_names per triangle")
    times = np.array(time, dtype=float) if not isinstance(time, (str, bytes)) else None
    if times is None or times.ndim != 1 or len(times) < 2 or not np.all(np.isfinite(times)) \
            or np.any(times < 0) or np.any(np.diff(times) <= 0):
        raise ValueError("time must be a 1D array of at least two finite, nonnegative, strictly increasing seconds")
    n = mesh.num_nodes
    by_region = None
    if isinstance(initial_temperature, Mapping):
        missing = [name for name in names if name not in initial_temperature]
        unknown = [k for k in initial_temperature if k not in names]
        if missing or unknown:
            raise ValueError(f"initial_temperature by region must name every region of mesh.region_names exactly; "
                             f"missing {missing}, unknown {unknown}")
        by_region = {name: _real(initial_temperature[name], f"initial_temperature[{name!r}]") for name in names}
        T0 = None                      # the solve sets each node's mixture enthalpy from the regions' own values
    else:
        T0 = np.array(initial_temperature, dtype=float)
        if T0.shape != (n,) or not np.all(np.isfinite(T0)):
            raise ValueError(f"initial_temperature must be finite with shape ({n},) or map region names to K")
    source = 0.0 if heat_source_density is None else _real(heat_source_density, "heat_source_density")
    dirichlet = _dirichlet(prescribed_temperature, n)
    fixed = np.array(list(dirichlet), dtype=int)
    if len(fixed):
        d0 = _sample(dirichlet, times[0])
        # near 0 a temperature is compared to 1 K, or to the problem's largest temperature where that is smaller (as
        # solve_phase_change_heat compares it)
        melting = [abs(float(m[key])) for m in regions.values() if isinstance(m, Mapping)
                   for key in ("solidus_temperature", "liquidus_temperature") if key in m]
        starts_all = list(by_region.values()) if by_region is not None else list(np.abs(T0))
        floor = min(1.0, max([*melting, *(abs(float(v)) for v in starts_all),
                              *(float(np.max(np.abs(_sample(dirichlet, t)))) for t in times)]))
        rounding = 32 * np.finfo(float).eps
        if by_region is None:
            gap, given = np.abs(T0[fixed] - d0), np.maximum(np.abs(T0[fixed]), np.abs(d0))
            if np.any(gap > rounding * np.maximum(given, floor)):
                raise ValueError("initial_temperature disagrees with the prescribed temperature at time[0]")
        else:
            # every region that touches a prescribed node must start at the prescribed value
            for node_id, value in zip(fixed, d0):
                touching = sorted({names[r] for r in reg[np.any(mesh.triangles == node_id, axis=1)]})
                starts = {name: by_region[name] for name in touching}
                tol = rounding * max(floor, abs(value), *(abs(v) for v in starts.values()))
                if any(abs(v - value) > tol for v in starts.values()):
                    raise ValueError(f"initial_temperature disagrees with the prescribed temperature at time[0] at node "
                                     f"{int(node_id)}, shared by regions {starts}: give the prescribed value per time, "
                                     f"starting at the regions' common initial temperature")
    G, Hc, B = _boundary(mesh, inward_heat_flux, convection)
    # every selected edge is validated as transient heat validates it: an edge listed twice (in one tag, reversed,
    # or in two tags) would otherwise be loaded twice, and an interior edge or a flux on a fully prescribed edge
    # is no exterior natural condition
    scalar_boundary_geometry(mesh, mesh.nodes, mesh.triangles, dirichlet, inward_heat_flux, convection)
    natural = bool(inward_heat_flux) or bool(convection)
    out = _regions.solve(mesh, regions, times, T0 if T0 is not None else np.zeros(n), dirichlet,
                         lambda t, i: _sample(dirichlet, t), G, Hc, B, source, lumped_mass,
                         (MAX_ITERATIONS, ITERATIONS_PER_NODE, MAX_HALVINGS, RELAXATION_STEPS, BALANCE_TOLERANCE,
                          _balance_kept),
                         PhaseChangeConvergenceError, by_region=by_region,
                         ambient=[float(pair[1]) for pair in (convection or {}).values()])
    hist, laws, node, wr = out["hist"], out["laws"], out["node"], out["weights_by_region"]
    R = len(laws)
    Ts, Hs = np.array(hist["T"]), np.array(hist["H"])
    # nodal liquid fraction: the latent-heat-weighted mean over the node's regions with L > 0 (else over its
    # regions with a melting range; 0 at a node of inert regions only)
    latent_weight = np.array([wr[r] * law.latent for r, law in enumerate(laws)])
    range_weight = np.array([wr[r] * float(law.phase_change) for r, law in enumerate(laws)])
    mix = np.where(latent_weight.sum(axis=0) > 0, latent_weight, range_weight)
    mix_total = mix.sum(axis=0)
    safe_total = np.where(mix_total > 0, mix_total, 1.0)
    stored, stored_r, latent, melted, fraction = [], [], [], [], []
    for T, H in zip(Ts, Hs):
        Hr, f = node.region_enthalpy(H, T)
        stored_r.append([float(np.sum(wr[r] * Hr[r])) for r in range(R)])
        stored.append(float(np.sum(wr.sum(axis=0) * H)) if lumped_mass else
                      float(sum(np.sum(out["masses"][r] @ Hr[r]) for r in range(R))))
        latent.append([float(np.sum(wr[r] * laws[r].latent * f[r])) for r in range(R)])
        melted.append([float(np.sum(wr[r] * f[r])) if laws[r].phase_change else 0.0 for r in range(R)])
        fraction.append(np.where(mix_total > 0, (mix * f).sum(axis=0) / safe_total, 0.0))
    stored_r, latent = np.array(stored_r), np.array(latent)
    tri = mesh.triangles
    p = mesh.nodes[tri]
    bb = np.roll(p[:, :, 1], -1, axis=1) - np.roll(p[:, :, 1], 1, axis=1)
    cc = np.roll(p[:, :, 0], 1, axis=1) - np.roll(p[:, :, 0], -1, axis=1)
    area = mesh.areas()
    flux = []
    for T in Ts:
        us, _ = out["kirchhoff"](T)
        u_tri = np.zeros(tri.shape)
        for r in range(R):
            sel = reg == r
            u_tri[sel] = us[r][tri[sel]]
        flux.append(-np.stack([(bb * u_tri).sum(axis=1), (cc * u_tri).sum(axis=1)], axis=1) / (2.0 * area)[:, None])
    Nt = len(times)
    empty = np.zeros((0, n))
    stack = lambda key: np.array(hist[key]) if hist[key] else empty   # noqa: E731
    G_hist = np.tile(G, (Nt - 1, 1))
    return PhaseChangeRegionsHeatResult(
        time=times, temperature=Ts, liquid_fraction=np.array(fraction), volumetric_enthalpy=Hs,
        heat_flux=np.array(flux), generated_heat_rate_per_depth=np.tile(out["F"], (Nt, 1)),
        reaction_heat_rate_per_depth=stack("reaction"), residual_heat_rate_per_depth=stack("residual"),
        heat_storage_rate_per_depth=stack("storage"), stored_heat_per_depth=np.array(stored),
        latent_heat_per_depth=latent, sensible_heat_per_depth=stored_r - latent, melted_area=np.array(melted),
        prescribed_node_ids=fixed, prescribed_temperature=np.array(hist["d"]).reshape(Nt, len(fixed)),
        node_coordinates=mesh.nodes.copy(), triangles=tri.copy(),
        regions=MappingProxyType({name: _frozen_material(regions[name]) for name in names}),
        iteration_count=np.array(hist["its"], dtype=int), newton_residuals=tuple(hist["res"]),
        outward_prescribed_heat_rate_per_depth=G_hist if natural else None,
        outward_convective_heat_rate_per_depth=stack("C") if natural else None)
