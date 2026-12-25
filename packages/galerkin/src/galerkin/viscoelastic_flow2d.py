# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D steady flow of a viscoelastic fluid (Oldroyd-B, Giesekus) on Taylor–Hood triangles, with the polymer stress in
log-conformation form.

Per metre of depth,

    rho (u . grad) u - div(2 eta_s eps(u)) - div(tau_p) + grad p = f,     div u = 0,
    tau_p = (eta_p / lambda) (c - I),     lambda c^nabla + P(c) = 0,
    Oldroyd-B: P(c) = c - I;     Giesekus: P(c) = (c - I) + alpha (c - I)^2,

c^nabla the upper-convected derivative of the conformation tensor c, eta_s the solvent viscosity (Pa s), eta_p the
polymer viscosity (Pa s), lambda the relaxation time (s) and alpha the Giesekus mobility factor (1). The models are
frozen records, ``OldroydB`` and ``Giesekus``.

The names: ``polymer_viscosity`` and ``solvent_viscosity`` are viscosities in Pa s like the ``dynamic_viscosity`` of
the other flow solvers; ``mobility_factor`` is the dimensionless Giesekus alpha, not a carrier mobility (galerkin's
semiconductor ``electron_mobility`` and ``hole_mobility`` are in m^2/(V s)). See
docs/packages/galerkin/viscoelastic_flow2d.md.
"""
import warnings
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy.sparse.linalg import splu

from . import _electrostatics_p2 as _p2
from . import _log_conformation as lc
from . import _viscoelastic_flow2d as _engine
from . import _viscoelastic_flow2d_inputs as _inputs
from . import _viscoelastic_resolution as _resolution
from ._conjugate_resolution import ResolutionWarning
from .core.backend import is_live
from .core.checks import finite_scalar, readonly_copy
from .mesh import Mesh
from ._public import ResultSurface, refuse_text

__all__ = ["Giesekus", "OldroydB", "ViscoelasticConvergenceError", "ViscoelasticFlowResult",
           "ViscoelasticOutletWarning", "ViscoelasticResolutionWarning", "channel_inflow_conformation",
           "solve_viscoelastic_flow"]

#: the largest Giesekus mobility factor accepted (above 1/2 the steady shear stress is not monotone in the rate)
MAXIMUM_MOBILITY_FACTOR = 0.5


class ViscoelasticConvergenceError(RuntimeError):
    """Newton's method with continuation in the relaxation time did not converge. ``history`` holds the normalized
    residual after every Newton step, in order; ``stages`` the relaxation times tried (s), in order;
    ``last_converged_relaxation_time`` the largest relaxation time that converged (s), or None. No partial result is
    returned."""

    def __init__(self, message, history, stages, last_converged_relaxation_time):
        super().__init__(message)
        self.history = tuple(float(r) for r in history)
        self.stages = tuple(float(s) for s in stages)
        self.last_converged_relaxation_time = (None if last_converged_relaxation_time is None
                                               else float(last_converged_relaxation_time))


class ViscoelasticResolutionWarning(ResolutionWarning):
    """The mesh may not resolve the polymer stress: the largest resolution indicator is at or above
    RESOLUTION_THRESHOLD. ``resolution_indicator`` is that value, ``position`` its vertex (x, y) in m, ``share`` the
    part of the vertices at or above the threshold and ``element_size`` h sqrt(t / I) in m, the cell size there that
    would bring the indicator to the threshold (set by the solver). The result is returned as solved."""

    def __init__(self, message):
        super().__init__(coarse=message)
        self.resolution_indicator = self.position = self.share = self.element_size = None


class ViscoelasticOutletWarning(UserWarning):
    """An exterior edge with neither a prescribed velocity nor a traction carries outflow: it is the stress-free end,
    sigma n = 0, which no fully developed viscoelastic flow has. ``tags`` names those boundaries (None for edges in no
    tag)."""

    def __init__(self, message, tags):
        super().__init__(message)
        self.tags = tuple(tags)


def _positive(value, name):
    if is_live(value):
        raise TypeError(f"{name}: galerkin.viscoelastic_flow2d takes NumPy values only")
    refuse_text(name, value)
    v = finite_scalar(value, name)
    if not v > 0:
        raise ValueError(f"{name} must be a finite real scalar > 0")
    return v


@dataclass(frozen=True, kw_only=True)
class OldroydB:
    """The Oldroyd-B model: tau_p = (eta_p / lambda) (c - I), lambda c^nabla + (c - I) = 0.

    polymer_viscosity: eta_p in Pa s (> 0). relaxation_time: lambda in s (> 0)."""
    polymer_viscosity: float
    relaxation_time: float

    def __post_init__(self):
        for name in ("polymer_viscosity", "relaxation_time"):
            object.__setattr__(self, name, _positive(getattr(self, name), name))

    mobility_factor = 0.0


@dataclass(frozen=True, kw_only=True)
class Giesekus:
    """The Giesekus model: tau_p = (eta_p / lambda) (c - I), lambda c^nabla + (c - I) + alpha (c - I)^2 = 0.

    polymer_viscosity: eta_p in Pa s (> 0). relaxation_time: lambda in s (> 0). mobility_factor: alpha, dimensionless,
    0 < alpha <= 1/2 (above 1/2 the steady shear stress is not monotone in the shear rate, so a steady flow need not
    be unique; refused)."""
    polymer_viscosity: float
    relaxation_time: float
    mobility_factor: float

    def __post_init__(self):
        for name in ("polymer_viscosity", "relaxation_time", "mobility_factor"):
            object.__setattr__(self, name, _positive(getattr(self, name), name))
        if self.mobility_factor > MAXIMUM_MOBILITY_FACTOR:
            raise ValueError(f"mobility_factor must be <= {MAXIMUM_MOBILITY_FACTOR:g} (got {self.mobility_factor:g}): "
                             "above 1/2 the Giesekus steady shear stress is not monotone in the shear rate, so a "
                             "steady flow need not be unique")


_MODELS = (OldroydB, Giesekus)
#: a traction tag is refused when u . n < -BACKFLOW_TOLERANCE max |u| at one of its vertices (amendment A5)
BACKFLOW_TOLERANCE = 1e-12
#: and below the rounding floor of the loads: u . n must also be < -BACKFLOW_ROUNDING eps sum |load| / eta_0, the
#: velocity that the rounding of the body force and traction drives (post hoc; a fluid at rest held by its pressure)
BACKFLOW_ROUNDING = 100.0
#: the resolution warning fires when the largest resolution indicator (B_w, see _viscoelastic_resolution) is at
#: least this; fixed on the calibration cases of the resolution registration (s/q 0.94: not separated, t = s)
RESOLUTION_THRESHOLD = 0.27
#: test switch of the registered injection j9 (always True otherwise): False takes force_per_depth from the surface
#: integral of the vertex stress instead of the consistent reaction
FORCE_FROM_REACTION = True


# -- the fully developed channel conformation ------------------------------------------------------------------

def _giesekus_shear(wi, alpha):
    """(c_xx, c_xy / sign, c_yy) of steady simple shear of the Giesekus model at the local Weissenberg number
    wi = lambda |gamma| >= 0, in the closed form of the registration's survey 3.1, written without cancellation."""
    wi = np.asarray(wi, dtype=float)
    x = 16.0 * alpha * (1.0 - alpha) * wi * wi
    sq = np.sqrt(1.0 + x)
    chi = np.sqrt(2.0 / (sq + 1.0))
    one_minus_chi = x / (sq + 1.0) ** 2 / (1.0 + chi)
    f = one_minus_chi / (1.0 + (1.0 - 2.0 * alpha) * chi)
    cxy = wi * (1.0 - f) ** 2 / (1.0 + (1.0 - 2.0 * alpha) * f)
    cyy = 1.0 - f
    cxx = cyy + 2.0 * f * (1.0 - alpha * f) / (alpha * (1.0 - f))
    return cxx, cxy, cyy


def _giesekus_stress(gamma, eta_s, eta_p, lam, alpha):
    """The total shear stress eta_s gamma + tau_p,xy(gamma) (Pa) of steady shear at the rate gamma >= 0."""
    _cxx, cxy, _cyy = _giesekus_shear(lam * gamma, alpha)
    return eta_s * gamma + eta_p / lam * cxy


_PANELS, _NODES = 64, 16


def _giesekus_mean_velocity(gamma_w, half, eta_s, eta_p, lam, alpha):
    """The mean velocity of the channel of half-width ``half`` with the wall shear rate gamma_w:
    U = h gamma_w / 2 - h / (2 tau_w^2) int_0^gamma_w t(g)^2 dg, t the shear stress of the rate (composite
    Gauss–Legendre)."""
    if gamma_w <= 0:
        return 0.0
    nodes, weights = np.polynomial.legendre.leggauss(_NODES)
    edges = np.linspace(0.0, gamma_w, _PANELS + 1)
    a, b = edges[:-1, None], edges[1:, None]
    g = 0.5 * (a + b) + 0.5 * (b - a) * nodes[None]
    integral = float(np.sum(0.5 * (b - a) * weights[None] * _giesekus_stress(g, eta_s, eta_p, lam, alpha) ** 2))
    tau_w = float(_giesekus_stress(gamma_w, eta_s, eta_p, lam, alpha))
    return half * gamma_w / 2 - half / (2 * tau_w ** 2) * integral


def channel_inflow_conformation(model, *, solvent_viscosity, width, mean_velocity, wall_coordinate=None):
    """The fully developed conformation of planar Poiseuille flow along x, as a callback (x, y) -> (..., 2, 2) for
    ``inflow_conformation``: a channel of ``width`` (m) between the walls y = wall_coordinate and
    y = wall_coordinate + width (wall_coordinate in m; None is 0 m: the public-API units rule allows no dimensional
    default), with the mean velocity ``mean_velocity`` (m/s, either sign), of the model
    (OldroydB or Giesekus) with the solvent viscosity eta_s (Pa s).

    Oldroyd-B in closed form: the velocity is Newtonian with eta_0 = eta_s + eta_p, gamma = du/dy,
    c = [[1 + 2 (lambda gamma)^2, lambda gamma], [lambda gamma, 1]]. Giesekus: the total shear stress is linear across
    the channel, eta_s gamma + tau_p,xy(gamma) = tau_w xi / h (xi from the centre line, h = width / 2), with the
    closed form of steady Giesekus shear for tau_p; the wall shear rate is the root (brentq) of the mean velocity,
    and gamma at each point the root of the stress (bisection; the stress is increasing for alpha <= 1/2). Points
    outside the channel are refused."""
    from scipy.optimize import brentq
    record = _inputs.model(model, _MODELS)
    eta_s = _inputs.scalar(solvent_viscosity, "solvent_viscosity", positive=True)
    W = _inputs.scalar(width, "width", positive=True)
    if is_live(mean_velocity) or is_live(wall_coordinate):
        raise TypeError("channel_inflow_conformation takes NumPy values only")
    refuse_text("mean_velocity", mean_velocity)
    refuse_text("wall_coordinate", wall_coordinate)
    U = finite_scalar(mean_velocity, "mean_velocity")
    y0 = 0.0 if wall_coordinate is None else finite_scalar(wall_coordinate, "wall_coordinate")
    eta_p, lam, alpha = record.polymer_viscosity, record.relaxation_time, record.mobility_factor
    half = W / 2
    if isinstance(record, OldroydB) or U == 0.0:
        gamma_w = 3.0 * abs(U) / half
        tau_w = (eta_s + eta_p) * gamma_w
    else:
        target = abs(U)
        hi = 3.0 * target / half
        while _giesekus_mean_velocity(hi, half, eta_s, eta_p, lam, alpha) < target:
            hi *= 2.0
        gamma_w = brentq(lambda g: _giesekus_mean_velocity(g, half, eta_s, eta_p, lam, alpha) - target, 0.0, hi,
                         xtol=1e-300, rtol=4 * np.finfo(float).eps, maxiter=500)
        tau_w = float(_giesekus_stress(gamma_w, eta_s, eta_p, lam, alpha))
    sign_u = 1.0 if U >= 0 else -1.0

    def conformation(x, y):
        y = np.asarray(y, dtype=float)
        shape = np.broadcast(np.asarray(x, dtype=float), y).shape
        y = np.broadcast_to(y, shape)
        xi = (y0 + half) - y                                        # du/dy > 0 below the centre line for U > 0
        if np.any(np.abs(xi) > half * (1 + 1e-12)):
            raise ValueError("channel_inflow_conformation: a point lies outside the channel walls")
        side = sign_u * np.sign(xi)
        if isinstance(record, OldroydB):
            wi = lam * gamma_w * np.abs(xi) / half
            cxx, cxy, cyy = 1.0 + 2.0 * wi * wi, wi, np.ones_like(wi)
        else:
            tau = tau_w * np.minimum(np.abs(xi) / half, 1.0)
            lo, hi_g = np.zeros_like(tau), np.full_like(tau, gamma_w)
            for _ in range(200):
                mid = 0.5 * (lo + hi_g)
                below = _giesekus_stress(mid, eta_s, eta_p, lam, alpha) < tau
                lo, hi_g = np.where(below, mid, lo), np.where(below, hi_g, mid)
            cxx, cxy, cyy = _giesekus_shear(lam * 0.5 * (lo + hi_g), alpha)
        out = np.empty(shape + (2, 2))
        out[..., 0, 0], out[..., 1, 1] = cxx, cyy
        out[..., 0, 1] = out[..., 1, 0] = side * cxy
        return out

    return conformation


# -- result ------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class ViscoelasticFlowResult(ResultSurface):
    """A steady viscoelastic flow, per metre of depth.

    Fields: mesh (a copy of the solved mesh); model (the record solved); velocity (N + E, 2) m/s at the P2 degrees
    of freedom (the nodes, then the midpoints of ``edges``); edges (E, 2); pressure (N,) Pa; conformation (N, 2, 2)
    c = exp(Psi) at the nodes, 1; log_conformation (N, 2, 2) Psi, 1; polymer_stress (N, 2, 2) Pa,
    tau_p = (eta_p / lambda)(c - I); first_normal_stress_difference (N,) Pa, tau_p,xx - tau_p,yy;
    velocity_gradient_projection (N, 2, 2) 1/s, the DEVSS-G field G ([c, d] ~ du_c/dx_d);
    volumetric_flow_rate_per_depth {tag: m^2/s}, outward, on every boundary edge tag; wall_shear_stress
    {tag: (E_tag,) Pa}, (-sigma n) . t at the edge midpoints with sigma the solvent plus polymer stress (as
    galerkin.stokes.StokesResult); force_per_depth {tag: (2,) N/m}, the force of the fluid on each
    prescribed-velocity tag from the consistent reaction of the full discrete momentum residual (the DEVSS-G term
    included); devss_force_per_depth {tag: (2,) N/m}, the DEVSS-G term's share of it (amendment A8;
    zero only in the limit G = grad u); weissenberg_number, lambda times the largest shear rate
    sqrt(2 eps:eps) at the quadrature points (amendment A9); newton_residuals, the normalized residual after every
    Newton step of every stage tried; iteration_count, their number; continuation, the relaxation times solved (s),
    in order; resolution_indicator (N,) 1, the indicator B_w at the vertices (0 where Psi is held), which raises
    ViscoelasticResolutionWarning at RESOLUTION_THRESHOLD or above (see the Resolution section of the page). Arrays
    are read-only.
    """
    mesh: Mesh
    model: object
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    conformation: np.ndarray
    log_conformation: np.ndarray
    polymer_stress: np.ndarray
    first_normal_stress_difference: np.ndarray
    velocity_gradient_projection: np.ndarray
    volumetric_flow_rate_per_depth: dict
    wall_shear_stress: dict
    force_per_depth: dict
    devss_force_per_depth: dict
    weissenberg_number: float
    newton_residuals: tuple
    iteration_count: int
    continuation: tuple
    resolution_indicator: np.ndarray

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "flow rates and forces"
    UNITS = MappingProxyType({
        "velocity": "m/s", "pressure": "Pa", "conformation": "1", "log_conformation": "1", "polymer_stress": "Pa",
        "first_normal_stress_difference": "Pa", "velocity_gradient_projection": "1/s",
        "volumetric_flow_rate_per_depth": "m^2/s", "wall_shear_stress": "Pa", "force_per_depth": "N/m",
        "devss_force_per_depth": "N/m", "weissenberg_number": "1", "iteration_count": "1", "continuation": "s",
        "resolution_indicator": "1"})


# -- the solve -----------------------------------------------------------------------------------------------------

def _start(system, eta_0):
    """The Stokes start: u, p from galerkin.stokes's saddle-point solve with eta_0, Psi = 0, G the L2 projection of
    grad u."""
    flow = system.flow
    u, pressure, multiplier, _reaction = flow.solve(eta_0 * flow.A)
    x = np.zeros(system.size)
    x[:2 * system.n2] = u
    x[system.n2 + system.symmetry_dofs] = 0.0             # a private symmetry plane: u_y = 0
    x[system.o_p:system.o_s] = pressure
    if system.gauge:
        x[system.o_m] = multiplier
    lu = splu(system.M1.tocsc())
    phi_dN = system.phi_dN
    for m, (e, f) in enumerate(((0, 0), (0, 1), (1, 0), (1, 1))):
        local = np.einsum("taj,tj->ta", phi_dN[..., f], u[e * system.n2:(e + 1) * system.n2][system.cells])
        rhs = np.bincount(system.tri.ravel(), weights=local.ravel(), minlength=system.n1)
        x[system.o_g + m * system.n1:system.o_g + (m + 1) * system.n1] = lu.solve(rhs)
    return x


def _from_state(system, state, record):
    """The full state vector of a previous result on the same mesh and model class."""
    if not isinstance(state, ViscoelasticFlowResult):
        raise ValueError("initial_state must be None or a ViscoelasticFlowResult")
    mesh = system.flow.mesh
    same = (state.mesh.nodes.shape == mesh.nodes.shape and np.array_equal(state.mesh.nodes, mesh.nodes)
            and np.array_equal(state.mesh.triangles, mesh.triangles))
    if not same:
        raise ValueError("initial_state comes from another mesh (its nodes or triangles differ)")
    if type(state.model) is not type(record):
        raise ValueError(f"initial_state comes from another model class ({type(state.model).__name__}, not "
                         f"{type(record).__name__})")
    x = np.zeros(system.size)
    n1, n2 = system.n1, system.n2
    x[:n2], x[n2:2 * n2] = state.velocity[:, 0], state.velocity[:, 1]
    fixed = np.array(sorted(system.flow.held), dtype=int)
    if len(fixed):
        x[fixed], x[fixed + n2] = system.u_values[fixed], system.u_values[fixed + n2]
    x[system.o_p:system.o_s] = state.pressure
    x[system.o_s:system.o_g] = _engine.components(np.asarray(state.log_conformation)).T.ravel()
    G = np.asarray(state.velocity_gradient_projection).reshape(n1, 4)
    x[system.o_g:system.o_m] = G.T.ravel()
    return x, float(state.continuation[-1]) if state.continuation else 0.0


def _wall_shear(system, record, x, edges, listed):
    """(-sigma n) . t at each edge midpoint, sigma = 2 eta_s eps(u) + tau_p (Psi linear along the edge), t the
    counterclockwise tangent, signed by the listed direction (as galerkin.stokes)."""
    flow = system.flow
    u, _p, psi, _G, _m = system.split(x)
    n2 = system.n2
    owner = {}
    for k, tri in enumerate(system.tri.tolist()):
        for a, b in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
            owner[(a, b)] = k
    grad, _area, _bary, _w, _pts = _p2.affine_geometry(flow.mesh)
    nodes = flow.mesh.nodes
    model = _engine.Model(record.polymer_viscosity, record.relaxation_time, record.mobility_factor)
    out = []
    for a, b in edges.tolist():
        k = owner[(a, b)]
        tri = system.tri[k].tolist()
        bary = np.zeros((1, 3))
        bary[0, tri.index(a)] = bary[0, tri.index(b)] = 0.5
        g = _p2.basis_gradients(grad[k:k + 1], bary)[0, 0]
        cell = system.cells[k]
        du = np.stack([g.T @ u[cell + c * n2] for c in range(2)])
        tau = _engine.symmetric(model.polymer_stress(lc.Exponential(_engine.symmetric(0.5 * (psi[a] + psi[b])))))
        sigma = system.eta_s * (du + du.T) + tau
        d = nodes[b] - nodes[a]
        n = np.array([d[1], -d[0]]) / np.hypot(d[0], d[1])
        s = np.array([-n[1], n[0]])
        out.append(-(s @ sigma @ n))
    out = np.array(out)
    return out * np.where(np.asarray(listed)[:, 0] == edges[:, 0], 1.0, -1.0)


def _surface_force(system, record, x, tag):
    """-int sigma n ds over the tag's edges with sigma at the vertices (pressure, 2 eta_s eps(u) from the owning
    triangle's P2 gradient, tau_p from Psi) and linear along each edge: the injection j9's force."""
    flow = system.flow
    u, p, psi, _G, _m = system.split(x)
    n2 = system.n2
    owner = {}
    for k, tri in enumerate(system.tri.tolist()):
        for a, b in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
            owner[(a, b)] = k
    grad, _area, _bary, _w, _pts = _p2.affine_geometry(flow.mesh)
    model = _engine.Model(record.polymer_viscosity, record.relaxation_time, record.mobility_factor)
    nodes = flow.mesh.nodes
    total = np.zeros(2)
    for a, b in flow.tag_edges(tag, "prescribed_velocity").tolist():
        k = owner[(a, b)]
        tri = system.tri[k].tolist()
        cell = system.cells[k]
        d = nodes[b] - nodes[a]
        n = np.array([d[1], -d[0]]) / np.hypot(d[0], d[1])
        sig = []
        for v in (a, b):
            bary = np.zeros((1, 3))
            bary[0, tri.index(v)] = 1.0
            g = _p2.basis_gradients(grad[k:k + 1], bary)[0, 0]
            du = np.stack([g.T @ u[cell + c * n2] for c in range(2)])
            tau = _engine.symmetric(model.polymer_stress(lc.Exponential(_engine.symmetric(psi[v]))))
            sig.append(-p[v] * np.eye(2) + system.eta_s * (du + du.T) + tau)
        total -= 0.5 * (sig[0] + sig[1]) @ n * np.hypot(d[0], d[1])
    return total


def _tag_dofs(flow, tag):
    """The held P2 dofs of a prescribed-velocity tag (its edges' nodes and midpoints, and its listed nodes)."""
    dofs = set()
    if tag in flow.mesh.boundary and tag not in flow.mesh.boundary_edges:
        dofs.update(np.asarray(flow.mesh.boundary[tag], dtype=int).tolist())
    for a, b in flow.tag_edges(tag, "prescribed_velocity").tolist():
        dofs.update((a, b, flow.space.edge_dof[(min(a, b), max(a, b))]))
    return np.array(sorted(d for d in dofs if d in flow.held), dtype=int)


def _natural_edges(system):
    """[(name, edges (E, 2))]: the exterior edges with no prescribed velocity (traction tags and edges with no
    condition, both stress-free or loaded natural boundaries), grouped by the first mesh tag that lists them; edges
    in no tag under the name None."""
    flow = system.flow
    held = flow.held
    free = [tuple(e) for e in flow.exterior.tolist()
            if flow.space.edge_dof[(min(e), max(e))] not in held]
    left = {tuple(sorted(e)): e for e in free}
    groups = []
    for tag in list(flow.traction) + [t for t in flow.mesh.boundary_edges if t not in flow.traction]:
        edges = flow.tag_edges(tag, "boundary_edges")
        mine = [left.pop(tuple(sorted(e))) for e in edges.tolist() if tuple(sorted(e)) in left]
        if mine:
            groups.append((tag, np.array(mine, dtype=int)))
    if left:
        groups.append((None, np.array(list(left.values()), dtype=int)))
    return groups


def _normal_velocity(system, x):
    """[(tag, edges, d, s, un)]: per group of _natural_edges, u . n at the vertices and the 5 Gauss points of every
    edge (E, 7), with d the edge vectors and s the positions along them."""
    flow = system.flow
    u = x[:2 * system.n2]
    n2 = system.n2
    nodes = flow.mesh.nodes
    s = np.concatenate([[0.0, 1.0], _inputs.edge_trace_points()])
    out = []
    for tag, edges in _natural_edges(system):
        d = nodes[edges[:, 1]] - nodes[edges[:, 0]]
        normal = np.column_stack([d[:, 1], -d[:, 0]]) / np.hypot(d[:, 0], d[:, 1])[:, None]
        mid = np.array([flow.space.edge_dof[(min(a, b), max(a, b))] for a, b in edges.tolist()])
        values = [np.stack([u[v], u[v + n2]], 1) for v in (edges[:, 0], edges[:, 1], mid)]
        trace = np.concatenate([np.stack(values[:2], 1), _inputs.edge_trace(*values)], axis=1)   # (E, 7, 2)
        out.append((tag, edges, d, s, np.einsum("bsc,bc->bs", trace, normal)))
    return out


def _refuse_backflow(system, x):
    """Amendment A5: a natural boundary (a traction tag, or an exterior edge with no condition, which is
    stress-free) with u . n < 0 at a vertex or at a point of the 5-point Gauss rule of one of its edges (the P2
    trace) is refused by name. u . n counts as negative below -1e-12 max |u| and below the loads' rounding floor
    (BACKFLOW_ROUNDING), so a fluid at rest under a body force is not refused for a velocity of rounding size."""
    flow = system.flow
    u = x[:2 * system.n2]
    speed = max(float(np.max(np.abs(u))), np.finfo(float).tiny)
    floor = BACKFLOW_ROUNDING * np.finfo(float).eps * float(np.sum(np.abs(flow.load))) / (system.eta_s + system.eta_p)
    nodes = flow.mesh.nodes
    for tag, edges, d, s, un in _normal_velocity(system, x):
        if np.any(un < -max(BACKFLOW_TOLERANCE * speed, floor)):
            e, k = np.unravel_index(int(np.argmin(un)), un.shape)
            point = nodes[edges[e, 0]] + s[k] * d[e]
            where = (f"tag {tag!r}" if tag is not None else
                     f"the exterior edge {edges[e].tolist()} (in no boundary tag)")
            kind = "traction" if tag in flow.traction else "stress-free boundary (no condition):"
            raise ValueError(f"{kind} {where} has backflow (u . n = {float(un[e, k]):.3e} m/s < 0 at "
                             f"{point.tolist()}): the conformation has no inflow condition there, so the problem is "
                             "not well posed; prescribe the velocity and the inflow conformation on that boundary, or "
                             "move it downstream")


def _warn_free_outlet(system, x):
    """W2: ViscoelasticOutletWarning, once, when an edge with no condition (not a traction tag, no prescribed velocity)
    has u . n above the backflow check's tolerance at a vertex or Gauss point (BACKFLOW_TOLERANCE max |u| and the
    loads' rounding floor, so a fluid at rest does not warn). A traction tag, even (0, 0), does not warn."""
    u = x[:2 * system.n2]
    speed = max(float(np.max(np.abs(u))), np.finfo(float).tiny)
    floor = BACKFLOW_ROUNDING * np.finfo(float).eps * float(np.sum(np.abs(system.flow.load))) / (system.eta_s +
                                                                                                 system.eta_p)
    limit = max(BACKFLOW_TOLERANCE * speed, floor)
    tags = [tag for tag, _edges, _d, _s, un in _normal_velocity(system, x)
            if tag not in system.flow.traction and np.any(un > limit)]
    if not tags:
        return
    names = ", ".join("edges in no boundary tag" if t is None else repr(t) for t in tags)
    warnings.warn(ViscoelasticOutletWarning(
        f"outflow through {names}, which has no condition: such an edge is the stress-free end (sigma n = 0), which "
        "a fully developed viscoelastic flow does not have, so the polymer stress and the velocity near it are not "
        "those of a longer domain. On one channel (4 heights long, eta_s = eta_p, wall Weissenberg number 1.8) the "
        "velocity in the last channel height moved by 22 % of the peak speed; not a general number. Prescribe the "
        "outflow profile, or a traction, or move the outlet at least one channel height further downstream",
        tags), stacklevel=4)


def _resolution_indicator(system, Psi, tau):
    """(I (N,), h (N,)): the B_w indicator at the vertices, 0 where Psi is held (inflow)."""
    flow = system.flow
    values = _resolution.indicators(flow.mesh.nodes, system.tri, Psi, tau, excluded=system.inflow_vertices,
                                    names=("B_w",))
    return values["B_w"], values["h"]


def _warn_resolution(nodes, indicator, h):
    k = int(np.argmax(indicator)) if indicator.size else 0
    largest = float(indicator[k]) if indicator.size else 0.0
    t = RESOLUTION_THRESHOLD
    if not largest >= t:
        return
    share = float(np.mean(indicator >= t))
    size = float(h[k] * np.sqrt(t / largest))
    where = tuple(float(c) for c in nodes[k])
    warning = ViscoelasticResolutionWarning(
        f"the mesh may not resolve the polymer stress: the resolution indicator reaches {largest:.3g} (threshold "
        f"{t:g}) at ({where[0]:.6g}, {where[1]:.6g}) m, and {share:.1%} of the vertices are at or above the threshold. "
        f"Cells of about {size:.3g} m there (now {float(h[k]):.3g} m) would bring it to the threshold. On the "
        "calibration cases an indicator this large went with a polymer-stress error of 10 % or more; check by "
        "solving again with every edge halved and comparing polymer_stress. Near a sharp corner, where the stress "
        "is singular, the indicator speaks about the corner")
    warning.resolution_indicator, warning.position, warning.share, warning.element_size = largest, where, share, size
    warnings.warn(warning, stacklevel=4)


def _solve(mesh, *, model, solvent_viscosity, mass_density, prescribed_velocity=None, traction=None,
           body_force_density=None, inflow_conformation=None, initial_state=None, element_order=2,
           coordinate_system="cartesian", symmetry=()):
    """(system, record, x, history, continuation) for the tests: x the converged full state vector. ``symmetry``
    (private, tests only): boundary tags of a symmetry plane y = const, u_y = 0 held and the shear traction free."""
    flow, record, eta_s, _rho, inflow = _inputs.prepare(
        mesh, model_record=model, model_classes=_MODELS, solvent_viscosity=solvent_viscosity,
        mass_density=mass_density, prescribed_velocity=prescribed_velocity, traction=traction,
        body_force_density=body_force_density, inflow_conformation=inflow_conformation,
        element_order=element_order, coordinate_system=coordinate_system)
    system = _engine.System(flow, eta_s, record.polymer_viscosity, record.mobility_factor, inflow, symmetry)
    if initial_state is None:
        start, lam_start = _start(system, eta_s + record.polymer_viscosity), 0.0
    else:
        start, lam_start = _from_state(system, initial_state, record)
    x, history, _tried, converged = _engine.continuation(
        system, record.polymer_viscosity, record.mobility_factor, record.relaxation_time, start, lam_start,
        ViscoelasticConvergenceError)
    return system, record, x, history, tuple(converged)


def solve_viscoelastic_flow(mesh, *, model, solvent_viscosity, mass_density, prescribed_velocity=None,
                            traction=None, body_force_density=None, inflow_conformation=None, initial_state=None,
                            element_order=2, coordinate_system="cartesian"):
    """Solve 2D steady flow of a viscoelastic fluid (OldroydB or Giesekus) on Taylor–Hood triangles with the polymer
    stress in log-conformation form; returns a ViscoelasticFlowResult.

    model: an OldroydB or Giesekus record (one model on the whole mesh). solvent_viscosity: eta_s in Pa s (> 0); the
        total (zero-shear) viscosity is eta_0 = eta_s + eta_p, beta = eta_s / eta_0. mass_density: rho in kg/m^3
        (>= 0; 0 is creeping flow).
    prescribed_velocity, traction, body_force_density: as in galerkin.stokes.solve_stokes.
    inflow_conformation: {tag: c}, c a constant symmetric positive definite 2x2 or a callback (x, y) -> (..., 2, 2),
        required on every prescribed-velocity tag with inflow (an edge with net prescribed inflow; a wall sliding
        along itself is none) and refused elsewhere;
        channel_inflow_conformation gives the fully developed channel value.
    initial_state: None (the Stokes start with eta_0, then continuation in the relaxation time) or a previous
        ViscoelasticFlowResult on the same mesh with the same model class (continuation from its relaxation time).
    element_order: 2 only. coordinate_system: "cartesian" only.

    Raises ViscoelasticConvergenceError when Newton with line search and continuation does not reach a normalized
    residual of 1e-10, and ValueError when a traction boundary has backflow (no inflow condition for the
    conformation there). Warns ViscoelasticResolutionWarning when the mesh may not resolve the polymer stress (the
    largest resolution_indicator at or above RESOLUTION_THRESHOLD) and ViscoelasticOutletWarning when an edge with
    no condition carries outflow; the result is returned either way.
    """
    system, record, x, history, converged = _solve(
        mesh, model=model, solvent_viscosity=solvent_viscosity, mass_density=mass_density,
        prescribed_velocity=prescribed_velocity, traction=traction, body_force_density=body_force_density,
        inflow_conformation=inflow_conformation, initial_state=initial_state, element_order=element_order,
        coordinate_system=coordinate_system)
    return _result(system, record, x, history, converged, list(prescribed_velocity or {}))


def _result(system, record, x, history, converged, prescribed_tags):
    """The ViscoelasticFlowResult of a converged state (refusing backflow through a traction boundary)."""
    _refuse_backflow(system, x)
    _warn_free_outlet(system, x)
    flow = system.flow
    mesh = flow.mesh
    n1, n2 = system.n1, system.n2
    u, pressure, psi, G, _m = system.split(x)
    lam = record.relaxation_time
    model = _engine.Model(record.polymer_viscosity, lam, record.mobility_factor)
    Psi = _engine.symmetric(psi)
    tau = _engine.symmetric(model.polymer_stress(lc.Exponential(Psi)))
    indicator, h = _resolution_indicator(system, Psi, tau)
    _warn_resolution(mesh.nodes, indicator, h)
    residual = system.residual(x, model, system.supg(x, lam))
    devss = np.zeros(system.size)
    devss[:2 * n2] = system.eta_a * (flow.A @ u)
    devss += system.J_constant[:, system.o_g:system.o_m] @ x[system.o_g:system.o_m]
    force, devss_force = {}, {}
    for tag in prescribed_tags:
        dofs = _tag_dofs(flow, tag)
        if FORCE_FROM_REACTION:
            force[tag] = readonly_copy(np.array([-np.sum(residual[dofs]), -np.sum(residual[dofs + n2])]))
        else:
            force[tag] = readonly_copy(_surface_force(system, record, x, tag))
        devss_force[tag] = readonly_copy(np.array([-np.sum(devss[dofs]), -np.sum(devss[dofs + n2])]))
    flow_rate, shear = {}, {}
    for tag in mesh.boundary_edges:
        edges = flow.tag_edges(tag, "boundary_edges")
        if len(edges):
            flow_rate[tag] = flow.boundary_flux(u, edges)
            listed = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
            shear[tag] = readonly_copy(_wall_shear(system, record, x, edges, listed))
    _uq, gradu, _psiq, _gpsi, _Gq = system.fields(x)
    eps = 0.5 * (gradu + np.swapaxes(gradu, -1, -2))
    gamma = np.sqrt(2.0 * np.einsum("tqab,tqab->tq", eps, eps))
    snapshot = Mesh(mesh.nodes.copy(), mesh.triangles.copy(), {k: v.copy() for k, v in mesh.boundary.items()},
                    {k: v.copy() for k, v in mesh.boundary_edges.items()},
                    None if mesh.regions is None else mesh.regions.copy(), mesh.region_names)
    return ViscoelasticFlowResult(
        snapshot, record, readonly_copy(np.stack([u[:n2], u[n2:]], axis=1)), readonly_copy(flow.space.edges),
        readonly_copy(pressure), readonly_copy(lc.expm(Psi)), readonly_copy(Psi), readonly_copy(tau),
        readonly_copy(tau[:, 0, 0] - tau[:, 1, 1]), readonly_copy(G.reshape(n1, 2, 2)), flow_rate, shear, force,
        devss_force, float(lam * np.max(gamma)) if gamma.size else 0.0, tuple(float(r) for r in history),
        len(history), converged, readonly_copy(indicator))
