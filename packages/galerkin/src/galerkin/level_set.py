# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D level sets and two-phase flow with surface tension: P2 level set on Taylor–Hood triangles, SI units.

The level set phi lives on the P2 Lagrange space of the mesh (the dofs of the Taylor–Hood velocity: the nodes, then
the edge midpoints). Phase "inside" is phi < 0 and phase "outside" phi > 0. Interface geometry (areas, centroids,
the interface length, the zero contour) is that of phi's piecewise-linear interpolant on the 4 sub-triangles of each
P2 triangle (its vertices and edge midpoints), integrated exactly.

- Advection: ``phi_t + u . grad phi = 0`` by Galerkin with SUPG (``tau = h_K / (2 |u|)`` per element, h_K the
  longest edge, |u| the largest quadrature-point speed) and Crank–Nicolson in time; one sparse LU per step. No
  inflow condition is imposed (the equation is not integrated by parts).
- Redistancing: every dof gets the exact distance to the zero contour of the piecewise-linear interpolant, with
  phi's sign kept, so the contour moves only by that linearization. An optional area correction then adds the
  constant that restores the initial inside area.
- Two-phase flow: incompressible Navier–Stokes on Taylor–Hood (P2/P1) with BDF2 after one backward-Euler step and
  Newton per step (normalized residual <= 1e-10, at most 10 solves), as galerkin.transient_navier_stokes. Density
  and viscosity follow ``rho = rho_out + (rho_in - rho_out)(1 - H_eps(phi))`` at the quadrature points with the
  smoothed Heaviside ``H_eps = 1/2 (1 + phi/eps + sin(pi phi/eps)/pi)`` on |phi| <= eps, eps = 1.5 h (h the longest
  mesh edge). Surface tension is the smoothed-delta Laplace–Beltrami form ``-sigma int (I - n n) : grad v
  delta_eps(phi) dx``, n = grad phi / |grad phi|, treated explicitly. Gravity is ``rho(phi) g``. Each step first
  advances phi with the velocity extrapolated ``2 u^n - u^(n-1)`` (u^0 on the first step), redistances, then solves
  the flow with the new phi.

See docs/packages/galerkin/level_set.md. NumPy and SciPy only.
"""
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from .core.solve import splu

from . import _flow_residual
from . import _navier_stokes_common as _ns_common
from . import _pressure_error, _saddle_point
from . import _p2_geometry as _p2
from . import _stokes_common as _stokes
from .core.backend import is_live
from .core.checks import readonly_copy, uniform_step
from .mesh import Mesh
from ._public import ResultSurface, refuse_text

__all__ = ["AreaChangeWarning", "LevelSetAdvectionResult", "TwoPhaseFlowResult", "TwoPhaseFlowConvergenceError", "advect_level_set",
           "redistance_level_set", "solve_two_phase_flow"]

#: a two-phase flow whose smaller phase changes by more than this part of its area, beside what crosses the boundary, warns
AREA_CHANGE = 0.01
#: what the area warning adds to its advice of interface-preserving redistancing
_PRESERVING_LIMIT = ('With "interface_preserving" a drop near rest under strong surface tension gets a false flow, larger on a finer mesh and without '
                     "a warning")
#: a level set this close to 0, as a part of the longest edge, is on the contour
ON_CONTOUR = 1e-12
#: Gauss points and weights on [0, 1/2] and [1/2, 1]: what crosses the boundary within a step
_GAUSS = np.polynomial.legendre.leggauss(4)
_STEP_POINTS = np.concatenate([(1 + _GAUSS[0])/4, (3 + _GAUSS[0])/4])
_STEP_WEIGHTS = np.tile(_GAUSS[1]/4, 2)
_NEWTON_STEPS = 10
_TOLERANCE = 1e-10
_THICKNESS = 1.5                  # eps = 1.5 h

#: test hooks for the registered injection checks (never set outside tests)
INJECT = {"surface_tension_sign": 1.0, "delta_scale": 1.0, "crank_nicolson": True, "redistance_shift": 0.0,
          "semi_implicit_sign": 1.0, "reused_single_solve": False, "preserve_interface": True,
          "indicator_on_p2": False, "closest_fallback_all": False, "normal_floor": True, "exact_curvature": None,
          "slip_coefficient_scale": 1.0, "slip_on_normal": False, "wall_velocity_sign": 1.0,
          "marangoni_sign": 1.0, "closest_single_candidate": False}

#: a private one-shot hook for restartable drivers: set "previous_velocity" to the (N+E, 2) velocity one step before
#: the next call's initial_velocity, and that call continues with BDF2 from its first step (instead of backward Euler),
#: matching an unsplit run to the Newton tolerance. Read and cleared at the start of solve_two_phase_flow.
CONTINUATION = {"previous_velocity": None}

_SURFACE_TENSION_SCHEMES = ("explicit", "semi_implicit")
_REDISTANCING = ("geometric", "interface_preserving", "p2_closest")
_SURFACE_TENSION_FORCES = ("laplace_beltrami", "balanced")
_REDISTANCE_WHEN = ("always", "gradient")
_CAPILLARY_TIME_STEP = ("refuse", "warn")
_CLOSEST_BAND = 3.0               # p2_closest: dofs within 3 eps of the contour
_CLOSEST_ITERATIONS = 8
_RELOCATIONS = 3                  # p2_closest: re-solves on the element that holds the point (amendment 4)
_BLEND_DECADES = 2.0              # p2_closest: the quality range over which d_P2 blends into the polygon distance
_GRADIENT_RANGE = 0.2             # redistance_when="gradient": redistance when max | |grad phi| - 1 | in band > this
_NORMAL_FLOOR = 1e-8              # relative to the median |grad phi| in the band
_NEWTON_JACOBIANS = ("exact", "reused")

#: the warnings solve_two_phase_flow, advect_level_set and redistance_level_set emit, as str.format templates (a caller
#: that maps them to its own codes matches these, not copies of their words). A step above the explicit capillary
#: bound with capillary_time_step="warn" or surface_tension_scheme="semi_implicit" (the ValueError of "refuse" starts
#: with the same text):
CAPILLARY_TIME_STEP_WARNING = ("the time step {dt:.4g} s exceeds the explicit capillary bound "
                               "sqrt(rho_mean h^3/(2 pi sigma)) = {bound:.4g} s, above which spurious currents grow "
                               "without bound")
#: ... followed, with surface_tension_scheme="semi_implicit", by:
SEMI_IMPLICIT_NOTE = "; semi_implicit delays that growth, it does not stop it"
#: redistancing="p2_closest" with the Newton band 3 eps wider than the inside phase's radius 2A/L:
BAND_RADIUS_WARNING = ("redistancing=\"p2_closest\": the band 3 eps = {band:.3g} m exceeds the inside phase's radius "
                       "2A/L = {radius:.3g} m; below a radius of about 1.5 h a dof exactly at the drop's centre can "
                       "then change with rounding: refine the mesh")

#: the zero contour meeting slip walls that have no contact_angle, at the start or later (solve_two_phase_flow; once
#: per wall, at its first contact):
WALL_WITHOUT_ANGLE_WARNING = ("the zero contour meets the slip wall(s) {tags}, which have no contact_angle, first at "
                              "t = {time:.6g} s: the angle there is not prescribed and drifts with the flow (a 60 degree "
                              "cap moved towards 55 degrees); give contact_angle, or keep the contour off the wall "
                              "unless the wall is a symmetry line the interface meets at 90 degrees")

#: contact_angle outside 60-110 degrees, the range of the review's whole runs (once per
#: wall, at the start):
CONTACT_ANGLE_RANGE_WARNING = ("contact_angle[{tag!r}] = {degrees:.4g} degrees is outside 60-110 degrees, where it is "
                               "not confirmed: in the review, drops moving to 45, 120 and 135 degrees broke up at the "
                               "wall, and so did caps started at their own angle of 120, 130 and 150 degrees")
#: the number of contact points on a contact-angle wall falling from one step to the next: drops merged (once per
#: wall):
CONTACT_MERGE_WARNING = ("the contact points on the wall {tag!r} went from {before} to {after} at t = {time:.6g} s: "
                         "drops merged on the wall, or a broken interface joined again; from here the result is not "
                         "confirmed (in the review, two 60 degree caps that merged broke up at the wall)")
#: the P2 zero curve within 2 h of a contact-angle wall sagging more than CONTACT_SAG_LIMIT h from its chords (once per
#: wall, at the first such step):
CONTACT_SAG_WARNING = ("the zero curve near the contact-angle wall {tag!r} sags {sag:.2g} h from its chords at "
                       "t = {time:.6g} s (most runs that stayed whole kept below 0.02 h, a few reached 0.04 h): the "
                       "interface may be breaking up at the wall; look in contact_lines for more contact points than "
                       "drops")
CONTACT_SAG_LIMIT = 0.1
#: more contact points on a contact-angle wall than twice the inside regions touching it (once per wall, at that step):
CONTACT_BREAK_WARNING = ("the interface broke up at the contact-angle wall {tag!r} at t = {time:.6g} s: {points} "
                         "contact points for {regions} inside region(s) touching it; do not use the results after "
                         "this time")
_CONFIRMED_ANGLES = (np.radians(60.0), np.radians(110.0))

# the 4 sub-triangles of a P2 triangle, as local dofs (vertices 0-2, then edges (0 1), (1 2), (2 0))
_SUB = np.array([[0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5]])
_LOCAL_BARY = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [.5, .5, 0], [0, .5, .5], [.5, 0, .5]])


@dataclass(frozen=True, eq=False)
class LevelSetAdvectionResult(ResultSurface):
    """An advected level set, per metre of depth.

    time (S+1,) s; level_set (S+1, N+E) m at the P2 dofs (the nodes, then the midpoints of ``edges``); edges (E, 2);
    area (S+1,) m^2 of the inside phase (phi < 0); redistance_fallbacks: with ``redistancing="p2_closest"``, the
    number of dofs that fell back to the polygon distance in each redistancing (empty otherwise). Arrays are
    read-only.
    """

    time: np.ndarray
    level_set: np.ndarray
    edges: np.ndarray
    area: np.ndarray
    redistance_fallbacks: tuple = ()

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "areas"
    UNITS = MappingProxyType({"time": "s", "level_set": "m", "area": "m^2"})


@dataclass(frozen=True, eq=False)
class TwoPhaseFlowResult(ResultSurface):
    """A two-phase flow, per metre of depth.

    time (S+1,) s; velocity (S+1, N+E, 2) m/s at the P2 dofs; pressure (S, N) Pa at the nodes, where pressure[k]
    belongs to time[k+1]; level_set (S+1, N+E) m; edges (E, 2); for the inside phase (phi < 0): area (S+1,) m^2,
    centroid (S+1, 2) m, mean_velocity (S+1, 2) m/s (``int_inside u / area``) and circularity (S+1,) (the
    perimeter of the circle of equal area over the length of the zero contour); newton_residuals (S,);
    pressure_error_estimate (S, N) Pa, the estimated error of the pressure, computed minus exact: an estimate, not
    a bound, mostly too large; redistance_fallbacks as in LevelSetAdvectionResult; contact_lines: with
    contact_angle, per time {tag: ((x, y), theta_h) per contact point} in m and radians (theta_h the angle of grad
    phi at the point, through the inside phase). Arrays are read-only.
    """

    time: np.ndarray
    velocity: np.ndarray
    pressure: np.ndarray
    level_set: np.ndarray
    edges: np.ndarray
    area: np.ndarray
    centroid: np.ndarray
    mean_velocity: np.ndarray
    circularity: np.ndarray
    newton_residuals: tuple
    pressure_error_estimate: np.ndarray = None
    redistance_fallbacks: tuple = ()
    contact_lines: tuple = ()

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "areas"
    UNITS = MappingProxyType({"time": "s", "velocity": "m/s", "pressure": "Pa", "level_set": "m", "area": "m^2",
                              "centroid": "m", "mean_velocity": "m/s", "circularity": "1",
                              "pressure_error_estimate": "Pa"})


class TwoPhaseFlowConvergenceError(RuntimeError):
    """Newton's method did not converge in a time step; ``time_index`` is the index into ``time`` of the instant
    that step reaches and ``history`` the normalized residuals after each Newton solve."""

    def __init__(self, message, time_index, history):
        super().__init__(message)
        self.time_index = int(time_index)
        self.history = tuple(float(r) for r in history)


# -- inputs --------------------------------------------------------------------------------------------------------

def _refuse(**values):
    for name, value in values.items():
        if value is None or callable(value):
            continue
        if isinstance(value, Mapping):
            for key, item in value.items():
                if not callable(item):
                    refuse_text(f"{name}[{key!r}]", item)
                    if is_live(item):
                        raise TypeError(f"{name}: galerkin.level_set takes NumPy values only")
            continue
        refuse_text(name, value)
        if is_live(value) or (isinstance(value, (tuple, list)) and any(is_live(v) for v in value)):
            raise TypeError(f"{name}: galerkin.level_set takes NumPy values only")
        if isinstance(value, (tuple, list)):
            for item in value:
                refuse_text(name, item)


def _times(time):
    t = np.array(time, dtype=float) if not isinstance(time, (str, bytes)) and not is_live(time) else None
    if t is None or t.ndim != 1 or len(t) < 2 or not np.all(np.isfinite(t)):
        raise ValueError("time must be a finite 1D array of at least two instants (s)")
    if np.any(np.diff(t) <= 0):
        raise ValueError("time must be strictly increasing")
    return t, uniform_step(t)


def _positive(value, name, allow_zero=False):
    if isinstance(value, (bool, np.bool_)) or np.ndim(value) != 0 or np.asarray(value).dtype.kind not in "iuf" \
            or not np.isfinite(value) or (value < 0 if allow_zero else value <= 0):
        raise ValueError(f"{name} must be a finite number {'>= 0' if allow_zero else '> 0'}")
    return float(value)


def _pair(value, name):
    if not isinstance(value, (tuple, list)) or len(value) != 2:
        raise ValueError(f"{name} must be a pair (inside phase phi < 0, outside phase phi > 0)")
    return tuple(_positive(v, f"{name} (each phase)") for v in value)


def _count(value, name):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < 0:
        raise ValueError(f"{name} must be an integer >= 0")
    return int(value)


def _flag(value, name):
    if not isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be True or False")
    return bool(value)


# -- the P2 level-set space ----------------------------------------------------------------------------------------

class AreaChangeWarning(UserWarning):
    """The smaller phase of solve_two_phase_flow lost or gained more than 1 % of its area by the end of the run."""


class _Space:
    """The P2 dofs of a mesh, element arrays, the sub-triangles and the interface geometry of a level set."""

    def __init__(self, mesh):
        if not isinstance(mesh, Mesh):
            raise ValueError("mesh must be a galerkin.mesh.Mesh")
        self.mesh = mesh
        self.space = _p2.space(mesh)
        self.n1, self.n2 = len(mesh.nodes), self.space.size
        p = mesh.nodes
        self.coords = np.concatenate([p, 0.5*(p[self.space.edges[:, 0]] + p[self.space.edges[:, 1]])])
        grad, area, bary, weights, points = _p2.affine_geometry(mesh)
        self.area = area
        self.values = _p2.basis(bary)                                   # (Q, 6)
        self.gradients = _p2.basis_gradients(grad, bary)                # (T, Q, 6, 2)
        self.weights = area[:, None]*weights[None, :]                   # (T, Q)
        self.points = points
        tri = mesh.triangles
        edges = np.linalg.norm(p[tri] - p[np.roll(tri, -1, axis=1)], axis=2)
        self.h_element = edges.max(axis=1)
        self.h = float(self.h_element.max())
        self.vertices = p[tri]                                          # (T, 3, 2)
        self.lambda_gradients = grad                                    # (T, 3, 2)
        cells = self.space.cells
        self.sub_dofs = cells[:, _SUB].reshape(-1, 3)                   # (4T, 3)
        self.sub_parent = np.repeat(np.arange(len(tri)), 4)
        self.sub_bary = np.tile(_LOCAL_BARY[_SUB], (len(tri), 1, 1))    # (4T, 3, 3) parent barycentrics
        self.mass = self.matrix(np.einsum("tq,qi,qj->tij", self.weights, self.values, self.values))
        self._mass_lu = None
        self.contact_walls = []                     # W-a: [{tag, dofs (E, 3), normal (2,), cos, sin}], set by the flow
        extent = np.ptp(p, axis=0)
        self.extent = float(extent.min())

    def matrix(self, local):
        cells, n = self.space.cells, self.n2
        rows = np.repeat(cells, 6, axis=1).ravel()
        cols = np.tile(cells, (1, 6)).ravel()
        return sp.csr_matrix((local.ravel(), (rows, cols)), shape=(n, n))

    def at_quadrature(self, phi):
        return np.einsum("qi,ti->tq", self.values, phi[self.space.cells])

    def gradient_at_quadrature(self, phi):
        return np.einsum("tqid,ti->tqd", self.gradients, phi[self.space.cells])

    def physical(self, parent, bary):
        """Points (..., 2) of parent barycentrics (..., 3) in the parent triangles."""
        return np.einsum("k...a,kad->k...d", bary, self.vertices[parent])

    # -- clipping ----------------------------------------------------------------------------------------------
    def pieces(self, phi):
        """The inside phase as triangles: (parent (K,), parent barycentrics (K, 3, 3)) and the zero contour as
        segments: (parent (S,), parent barycentrics (S, 2, 3))."""
        vals = phi[self.sub_dofs]
        return _clip(self.sub_parent, self.sub_bary, vals)

    def measures(self, phi, velocity=None):
        """Inside area, centroid, mean velocity (if a P2 velocity (n2, 2) is given) and contour length."""
        parent, tri, seg_parent, seg = self.pieces(phi)
        area, centroid, mean_u = 0.0, np.full(2, np.nan), np.full(2, np.nan)
        if len(parent):
            lam = tri[:, :, 1:]                                            # (K, 3, 2) in (lambda1, lambda2)
            d1, d2 = lam[:, 1] - lam[:, 0], lam[:, 2] - lam[:, 0]
            pieces_area = self.area[parent]*np.abs(d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0])
            area = float(pieces_area.sum())
            corners = self.physical(parent, tri)                           # (K, 3, 2)
            centroid = (pieces_area[:, None]*corners.mean(axis=1)).sum(axis=0)/area
            if velocity is not None:
                mids = 0.5*(tri + np.roll(tri, -1, axis=1))                  # (K, 3, 3) edge midpoints: degree 2
                values = _p2.basis(mids.reshape(-1, 3)).reshape(len(parent), 3, 6)
                local = velocity[self.space.cells[parent]]                   # (K, 6, 2)
                u = np.einsum("kqi,kid->kqd", values, local).mean(axis=1)
                mean_u = (pieces_area[:, None]*u).sum(axis=0)/area
        length = 0.0
        if len(seg_parent):
            ends = self.physical(seg_parent, seg)                          # (S, 2, 2)
            length = float(np.linalg.norm(ends[:, 1] - ends[:, 0], axis=1).sum())
        return area, centroid, mean_u, length

    def segments(self, phi):
        _parent, _tri, seg_parent, seg = self.pieces(phi)
        return self.physical(seg_parent, seg)

    def vertex_elements(self):
        """For each mesh vertex, the set of elements that contain it (built once)."""
        if getattr(self, "_vertex_elements", None) is None:
            around = [set() for _ in range(self.n1)]
            for t, tri in enumerate(self.mesh.triangles.tolist()):
                for v in tri:
                    around[v].add(t)
            self._vertex_elements = around
        return self._vertex_elements

    def curvature(self, phi):
        """kappa_h (T, Q): the divergence of the L2 projection onto P2 of the unit normal grad phi / |grad phi|. The
        normal is set to zero where |grad phi| is below 1e-8 times its median over the band |phi| < eps (a drop's
        centre, far corners), so no non-finite or large value enters the projection."""
        g = self.gradient_at_quadrature(phi)
        norm = np.linalg.norm(g, axis=2)
        band = np.abs(self.at_quadrature(phi)) < _THICKNESS*self.h
        if INJECT["normal_floor"]:
            scale = float(np.median(norm[band])) if band.any() else 1.0
            ok = norm > _NORMAL_FLOOR*scale
            n = np.where(ok[..., None], g/np.where(ok, norm, 1.0)[..., None], 0.0)
        else:
            n = g/norm[..., None]
        if self._mass_lu is None:
            self._mass_lu = splu(self.mass.tocsc())
        cells = self.space.cells
        rhs = [np.bincount(cells.ravel(), weights=np.einsum("tq,qi,tq->ti", self.weights, self.values,
                                                           n[..., d]).ravel(), minlength=self.n2) for d in range(2)]
        comps = [self._mass_lu.solve(r) for r in rhs]
        if self.contact_walls:
            comps = self._wall_normal(phi, rhs, comps)
        div = np.zeros(self.weights.shape)
        for d in range(2):
            div += np.einsum("tqi,ti->tq", self.gradients[..., d], comps[d][cells])
        return div

    def _wall_normal(self, phi, rhs, plain):
        """The projection with Dirichlet values at the wall dofs with |phi| < 3 eps: n . n_w = -cos(theta_e) and the
        tangential part +-sin(theta_e), signed like the unconstrained projection there (W-a, item 1)."""
        fixed, values = [], [[], []]
        band = _CLOSEST_BAND*_THICKNESS*self.h
        for wall in self.contact_walls:
            dofs = np.unique(wall["dofs"])
            dofs = dofs[np.abs(phi[dofs]) < band]
            nw = wall["normal"]
            tw = np.array([-nw[1], nw[0]])
            sign = np.sign(plain[0][dofs]*tw[0] + plain[1][dofs]*tw[1])
            sign[sign == 0] = 1.0
            vec = -wall["cos"]*nw[None, :] + (sign*wall["sin"])[:, None]*tw[None, :]
            fixed.append(dofs)
            values[0].append(vec[:, 0])
            values[1].append(vec[:, 1])
        if not fixed:
            return plain
        dofs, first = np.unique(np.concatenate(fixed), return_index=True)
        vx, vy = np.concatenate(values[0])[first], np.concatenate(values[1])[first]
        if not len(dofs):
            return plain
        free = np.setdiff1d(np.arange(self.n2), dofs)
        M = self.mass.tocsr()
        lu = splu(M[free][:, free].tocsc())
        out = []
        for r, v in zip(rhs, (vx, vy)):
            comp = np.zeros(self.n2)
            comp[dofs] = v
            comp[free] = lu.solve(r[free] - M[free][:, dofs] @ v)
            out.append(comp)
        return out


def _outflow(flow, edges, phi, u):
    """The inside phase that leaves through the exterior edges, m^2/s: int u . n ds where phi < 0, phi linear on each half of
    an edge as in the areas, u quadratic along it. ``edges``: the exterior edges' dofs (two ends, midpoint), lengths, normals."""
    dofs, length, normal = edges
    un = u[dofs]*normal[:, :1] + u[dofs + flow.n2]*normal[:, 1:]
    level, total = phi[dofs], 0.0

    def speed(s):
        return un[:, 0]*(1 - s)*(1 - 2*s) + un[:, 1]*s*(2*s - 1) + 4*un[:, 2]*s*(1 - s)
    for start, first, last in ((0.0, level[:, 0], level[:, 2]), (0.5, level[:, 2], level[:, 1])):
        crossed = (first < 0) != (last < 0)
        zero = start + 0.5*np.where(crossed, first/np.where(crossed, first - last, 1.0), 0.0)
        a = np.where((first >= 0) & crossed, zero, start)
        b = np.where(crossed & (first < 0), zero, start + 0.5)
        inside = (first < 0) | (last < 0)
        total += float(np.sum(inside*length*(b - a)*(speed(a) + 4*speed(0.5*(a + b)) + speed(b))/6))
    return total


def _passes(flow, edges, u):
    """Whether the fluid of the velocity ``u`` goes through the exterior edges anywhere, beyond rounding."""
    dofs, _length, normal = edges
    through = u[dofs]*normal[:, :1] + u[dofs + flow.n2]*normal[:, 1:]
    return bool(np.max(np.abs(through)) > 1e-12*np.max(np.abs(u)))


class _Upstream:
    """The level set at points a short way from the exterior dofs, found by walking from triangle to triangle."""

    def __init__(self, space, edges):
        tri = space.mesh.triangles
        self.space, self.edges = space, edges
        corners = space.vertices
        first, second = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
        twice = first[:, 0]*second[:, 1] - first[:, 1]*second[:, 0]
        one = np.stack([second[:, 1], -second[:, 0]], axis=1)/twice[:, None]
        two = np.stack([-first[:, 1], first[:, 0]], axis=1)/twice[:, None]
        self.gradient = np.stack([-one - two, one, two], axis=1)                  # (T, 3, 2) of the barycentrics
        # the triangle across the side opposite each corner, or -1
        sides = np.sort(tri[:, [[1, 2], [2, 0], [0, 1]]].reshape(-1, 2), axis=1)
        order = np.lexsort((sides[:, 1], sides[:, 0]))
        same = np.flatnonzero(np.all(sides[order][1:] == sides[order][:-1], axis=1))
        across = np.full(len(sides), -1)
        across[order[same]], across[order[same + 1]] = order[same + 1]//3, order[same]//3
        self.across = across.reshape(-1, 3)
        self.dofs = np.unique(edges[0])
        self.owner = np.empty(space.n2, dtype=int)
        self.owner[space.space.cells] = np.arange(len(tri))[:, None]
        self.owner = self.owner[self.dofs]
        outward = np.zeros((space.n2, 2))
        for corner in range(3):
            np.add.at(outward, edges[0][:, corner], edges[2])
        self.outward = outward[self.dofs]

    def value(self, phi, points):
        """``phi`` at the points, one for each exterior dof; at a point outside, where the walk met the boundary."""
        cell, rows = self.owner.copy(), np.arange(len(points))
        for _ in range(100):                                                    # far more elements than a step can cross
            offset = points - self.space.vertices[cell, 0]
            bary = np.einsum("pad,pd->pa", self.gradient[cell], offset)
            bary[:, 0] += 1.0
            side = np.argmin(np.where(self.across[cell] >= 0, bary, np.inf), axis=1)
            move = (bary[rows, side] < -1e-12) & (self.across[cell, side] >= 0)
            if not move.any():
                break
            cell = np.where(move, self.across[cell, side], cell)
        bary = np.maximum(bary, 0.0)
        bary /= bary.sum(axis=1, keepdims=True)
        return np.einsum("pi,pi->p", _p2.basis(bary), phi[self.space.space.cells[cell]])

    def crossed(self, flow, before, after, u_before, u_after, dt):
        """The inside phase that leaves in one step, m^2. The boundary's level set within the step is what the flow brings
        there: where it leaves, that of the step's start upstream; where it enters, that of the step's end downstream. Read at
        the two ends alone, a phase that comes to the boundary or parts from it within the step is counted wrong."""
        mean, x = 0.5*(u_before + u_after), self.space.coords[self.dofs]
        u = np.stack([mean[self.dofs], mean[self.dofs + flow.n2]], axis=1)
        leaves, total = np.einsum("pd,pd->p", u, self.outward)[:, None] >= 0, 0.0
        for s, weight in zip(_STEP_POINTS, _STEP_WEIGHTS):
            points = np.where(leaves, x - s*dt*u, x + (1 - s)*dt*u)
            level = np.empty(self.space.n2)
            level[self.dofs] = np.where(leaves[:, 0], self.value(before, points), self.value(after, points))
            total += weight*dt*_outflow(flow, self.edges, level, (1 - s)*u_before + s*u_after)
        return total


def _warn_area(area, crossed, whole, corrected=False, closed=True, preserving=False):
    """Warn when the area of the smaller phase changed by more than AREA_CHANGE of itself, not counting ``crossed``, the inside
    phase that left the domain of area ``whole``. ``corrected``: the run held the initial area, which is wrong by what crossed.
    ``closed``: nothing can cross. ``preserving``: the run already redistances with "interface_preserving", or never does, so it is not
    advised."""
    inside = area[0] <= 0.5*whole
    phase, smaller, sign = ("inside", area[0], 1) if inside else ("outside", whole - area[0], -1)
    if corrected:
        if abs(crossed) > AREA_CHANGE*smaller:
            way = "left through" if sign*crossed > 0 else "entered through"
            instead = "Leave area_correction out" if preserving else f'Give redistancing="interface_preserving" instead. {_PRESERVING_LIMIT}'
            warnings.warn(f"{100*abs(crossed)/smaller:.2g} % of the {phase} phase {way} the boundary, and area_correction=True undid it, "
                          f"because it holds the initial area: the result is wrong. {instead}", AreaChangeWarning, stacklevel=3)
        return
    change = sign*(area[-1] + crossed - area[0])/smaller
    if abs(change) > AREA_CHANGE:
        correct = "area_correction=True, which restores the initial area after each redistancing"
        if preserving:
            advice = f"Give {correct}, or refine the mesh" if closed else "Refine the mesh"
        else:
            advice = f'Give {correct + ", or " if closed else ""}redistancing="interface_preserving", or refine the mesh. {_PRESERVING_LIMIT}'
        warnings.warn(f"the {phase} phase has {'lost' if change < 0 else 'gained'} {100*abs(change):.2g} % of its area over the run, not "
                      f"counting what crossed the boundary: redistancing and advection do not keep it exactly. {advice}",
                      AreaChangeWarning, stacklevel=3)


def _clip(parent, bary, vals):
    """Clip triangles (parent barycentric corners (K, 3, 3), corner values (K, 3) of a linear function) to the
    region value < 0. Returns (parent of each inside triangle, its corners) and (parent of each zero-contour segment,
    its two ends), all in parent barycentrics."""
    neg = vals < 0
    count = neg.sum(axis=1)
    out_parent, out_tri = [parent[count == 3]], [bary[count == 3]]
    seg_parent, seg = [], []

    def cut(a, b, va, vb):                                                 # the zero of the edge a -> b
        t = va/(va - vb)
        return a + t[:, None]*(b - a)
    for c in (1, 2):
        rows = np.flatnonzero(count == c)
        if not len(rows):
            continue
        # the odd corner: the negative one (c = 1) or the non-negative one (c = 2)
        odd = np.argmax(neg[rows] if c == 1 else ~neg[rows], axis=1)
        j1, j2 = (odd + 1) % 3, (odd + 2) % 3
        corner = bary[rows, odd]
        b1, b2 = bary[rows, j1], bary[rows, j2]
        v0, v1, v2 = vals[rows, odd], vals[rows, j1], vals[rows, j2]
        p1, p2 = cut(corner, b1, v0, v1), cut(corner, b2, v0, v2)
        seg_parent.append(parent[rows])
        seg.append(np.stack([p1, p2], axis=1))
        if c == 1:
            out_parent.append(parent[rows])
            out_tri.append(np.stack([corner, p1, p2], axis=1))
        else:
            out_parent += [parent[rows], parent[rows]]
            out_tri += [np.stack([b1, b2, p2], axis=1), np.stack([b1, p2, p1], axis=1)]
    cat = (lambda xs, shape: np.concatenate(xs) if xs else np.zeros(shape))    # noqa: E731
    return (cat(out_parent, (0,)).astype(int), cat(out_tri, (0, 3, 3)), cat(seg_parent, (0,)).astype(int),
            cat(seg, (0, 2, 3)))


def _distance(points, segments, chunk=4096):
    """(P,) distance of every point (P, 2) to the nearest segment (S, 2, 2)."""
    if not len(segments):
        raise ValueError("the level set has no zero contour (only one phase): it cannot be redistanced")
    a, b = segments[:, 0], segments[:, 1]
    ab = b - a
    length2 = np.maximum(np.einsum("sd,sd->s", ab, ab), np.finfo(float).tiny)
    out = np.empty(len(points))
    for start in range(0, len(points), chunk):
        x = points[start:start + chunk, None, :]                           # (C, 1, 2)
        t = np.clip(np.einsum("csd,sd->cs", x - a[None], ab)/length2[None], 0.0, 1.0)
        nearest = a[None] + t[..., None]*ab[None]
        out[start:start + chunk] = np.sqrt(np.min(np.sum((x - nearest)**2, axis=2), axis=1))
    return out


def _closest_p2(space, phi, band):
    """The distance of every dof to the zero curve of the P2 field: closest-point Newton (Chopp 2001) on the quadratic
    of the element holding the nearest point of the piecewise-linear contour, for dofs nearer than ``band``; the
    polygon distance elsewhere and wherever Newton fails. Returns (distance, number of fallbacks)."""
    _p, _t, seg_parent, seg = space.pieces(phi)
    if not len(seg_parent):
        raise ValueError("the level set has no zero contour (only one phase): it cannot be redistanced")
    ends = space.physical(seg_parent, seg)                                  # (S, 2, 2)
    x = space.coords
    a, ab = ends[:, 0], ends[:, 1] - ends[:, 0]
    l2 = np.maximum(np.einsum("sd,sd->s", ab, ab), np.finfo(float).tiny)
    # stage 3 amendment 5: every segment whose polygon distance is within B = 2 sigma_max of the nearest one is a
    # candidate (sigma_s, the sag of the P2 curve from its chord s, at the quarter points: |phi|/|grad phi|), so a
    # segment whose curve piece can hold the closest point is never left out; one start per candidate element
    bound = 0.0 if INJECT["closest_single_candidate"] else 2.0*_largest_sag(space, phi, seg_parent, ends)
    dist = np.empty(len(x))
    pair_dof, pair_elem, pair_start = [], [], []
    for first in range(0, len(x), 2048):
        xx = x[first:first + 2048, None, :]
        s_ = np.clip(np.einsum("csd,sd->cs", xx - a[None], ab)/l2[None], 0.0, 1.0)
        near = a[None] + s_[..., None]*ab[None]
        d = np.sqrt(np.sum((xx - near)**2, axis=2))
        k = np.argmin(d, axis=1)
        rows = np.arange(len(k))
        dmin = d[rows, k]
        dist[first:first + 2048] = dmin
        inside = np.flatnonzero(dmin < band)
        if not len(inside):
            continue
        if bound > 0.0:
            cand_row, cand_seg = np.nonzero(d[inside] <= (dmin[inside] + bound)[:, None])
            cand_row = inside[cand_row]
        else:
            cand_row, cand_seg = inside, k[inside]
        # one start per (dof, element): the candidate segment of that element nearest the dof
        order = np.lexsort((d[cand_row, cand_seg], seg_parent[cand_seg], cand_row))
        cand_row, cand_seg = cand_row[order], cand_seg[order]
        key = np.stack([cand_row, seg_parent[cand_seg]], axis=1)
        keep = np.ones(len(key), dtype=bool)
        keep[1:] = np.any(key[1:] != key[:-1], axis=1)
        cand_row, cand_seg = cand_row[keep], cand_seg[keep]
        pair_dof.append(first + cand_row)
        pair_elem.append(seg_parent[cand_seg])
        pair_start.append(near[cand_row, cand_seg])
    if not pair_dof:
        return dist, 0
    pdof = np.concatenate(pair_dof)
    e = np.concatenate(pair_elem)
    p0 = np.concatenate(pair_start)
    xs = x[pdof]
    tri = space.mesh.triangles

    def newton(elems, start, target):
        """Closest-point Newton on p - x + mu grad phi(p) = 0, phi(p) = 0 on each element's quadratic (its Hessian is
        constant); returns p, phi(p), grad phi(p) and p's barycentrics in the element."""
        V = space.vertices[elems]                                           # (P, 3, 2)
        Jinv = np.linalg.inv(np.stack([V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]], axis=2))
        dlam = space.lambda_gradients[elems]                                # (P, 3, 2)
        coef = phi[space.space.cells[elems]]                                # (P, 6)

        def bary(q):
            l12 = np.einsum("pab,pb->pa", Jinv, q - V[:, 0])
            return np.stack([1 - l12[:, 0] - l12[:, 1], l12[:, 0], l12[:, 1]], axis=1)

        def value_gradient(q):
            lam = bary(q)
            N = np.concatenate([lam*(2*lam - 1)] + [4*lam[:, [i]]*lam[:, [j]] for i, j in _p2.LOCAL_EDGES], axis=1)
            G = [(4*lam[:, [i]] - 1)*dlam[:, i] for i in range(3)]
            G += [4*(lam[:, [j]]*dlam[:, i] + lam[:, [i]]*dlam[:, j]) for i, j in _p2.LOCAL_EDGES]
            return np.sum(coef*N, axis=1), np.einsum("pk,pkd->pd", coef, np.stack(G, axis=1))

        hess = [4*np.einsum("pa,pb->pab", dlam[:, i], dlam[:, i]) for i in range(3)]
        hess += [4*(np.einsum("pa,pb->pab", dlam[:, i], dlam[:, j]) + np.einsum("pa,pb->pab", dlam[:, j], dlam[:, i]))
                 for i, j in _p2.LOCAL_EDGES]
        H = np.einsum("pk,kpab->pab", coef, np.array(hess))                 # (P, 2, 2)
        q = start.copy()
        f, g = value_gradient(q)
        mu = np.sum((target - q)*g, axis=1)/np.maximum(np.sum(g*g, axis=1), np.finfo(float).tiny)
        eye = np.eye(2)[None]
        for _ in range(_CLOSEST_ITERATIONS):
            J = np.zeros((len(q), 3, 3))
            J[:, :2, :2] = eye + mu[:, None, None]*H
            J[:, :2, 2] = g
            J[:, 2, :2] = g
            rhs = -np.concatenate([q - target + mu[:, None]*g, f[:, None]], axis=1)
            ok = np.abs(np.linalg.det(J)) > np.finfo(float).tiny
            step = np.zeros_like(rhs)
            step[ok] = np.linalg.solve(J[ok], rhs[ok][..., None])[..., 0]
            q = q + step[:, :2]
            mu = mu + step[:, 2]
            f, g = value_gradient(q)
        return q, f, g, bary(q)

    p, f, g, lam = newton(e, p0, xs)
    # relocate (stage 3 amendment 4): a point that left its element is solved again on the element holding it; the
    # relocated result is a further candidate of the dof, and the first one is kept (amendment 5's addendum)
    first_e, first = e.copy(), (p.copy(), f.copy(), g.copy(), lam.copy())
    around = space.vertex_elements()
    relocated = np.zeros(len(e), dtype=bool)
    for _ in range(_RELOCATIONS):
        out = np.flatnonzero(np.all(np.isfinite(p), axis=1) & (lam.min(axis=1) < -1e-10))
        if not len(out):
            break
        moved = []
        for k in out.tolist():
            best, best_min = e[k], lam[k].min()
            for cand in set().union(*(around[v] for v in tri[e[k]].tolist())):
                Vc = space.vertices[cand]
                l12 = np.linalg.solve(np.stack([Vc[1] - Vc[0], Vc[2] - Vc[0]], axis=1), p[k] - Vc[0])
                m = min(1 - l12.sum(), l12[0], l12[1])
                if m > best_min:
                    best, best_min = cand, m
            if best != e[k]:
                e[k] = best
                moved.append(k)
        if not moved:
            break
        moved = np.array(moved)
        relocated[moved] = True
        pm, fm, gm, lm = newton(e[moved], p[moved], xs[moved])
        p[moved], f[moved], g[moved], lam[moved] = pm, fm, gm, lm
    again = np.flatnonzero(relocated)
    pdof, p0, xs = np.concatenate([pdof, pdof[again]]), np.concatenate([p0, p0[again]]), np.concatenate([xs, xs[again]])
    e = np.concatenate([first_e, e[again]])
    p, f, g, lam = (np.concatenate([a_, b_[again]]) for a_, b_ in zip(first, (p, f, g, lam)))
    r = xs - p
    rn = np.linalg.norm(r, axis=1)
    gn = np.maximum(np.linalg.norm(g, axis=1), np.finfo(float).tiny)
    tangential = np.abs(r[:, 0]*g[:, 1] - r[:, 1]*g[:, 0])/np.maximum(rn*gn, np.finfo(float).tiny)
    # the quality q (<= 1: the registered acceptance) and a blend weight continuous in it: d_P2 for q <= 1, the polygon
    # distance for q >= 100, log-linear between (stage 3 amendment 3), so the field is continuous in its input
    tang_ratio = np.where(rn <= 1e-12, 0.0, tangential/1e-8)
    q = np.maximum.reduce([np.abs(f)/(1e-10*space.h), tang_ratio, np.linalg.norm(p - p0, axis=1)/space.h])
    finite = np.all(np.isfinite(p), axis=1) & np.isfinite(q)
    with np.errstate(divide="ignore", invalid="ignore"):
        w = np.where(finite, np.clip(np.log10(np.maximum(q, 1.0))/_BLEND_DECADES, 0.0, 1.0), 1.0)
    if INJECT["closest_fallback_all"]:
        w[:] = 1.0
    rn = np.where(finite, rn, 0.0)
    # a failed candidate blends towards d_min + B, which is at least the P2 distance (B >= 2 sigma_max), so it cannot
    # undercut a valid one (amendment 5, second addendum); with one candidate (B = 0) this is amendment 3's blend
    value = (1 - w)*rn + w*(dist[pdof] + bound)
    # the smallest candidate per dof (a minimum over candidates is continuous in phi)
    order = np.lexsort((value, pdof))
    first_of = np.ones(len(order), dtype=bool)
    first_of[1:] = pdof[order][1:] != pdof[order][:-1]
    best = order[first_of]
    sel = pdof[best]
    dist[sel] = value[best]
    w = w[best]
    for point, direction in _contact_rays(space, phi):
        r = x - point
        along = np.maximum(r @ direction, 0.0)
        dist = np.minimum(dist, np.linalg.norm(r - along[:, None]*direction[None, :], axis=1))
    return dist, int(np.count_nonzero(w > 0))


def _largest_sag(space, phi, seg_parent, ends):
    """The largest distance sigma of the P2 zero curve from its chords (the polygon segments, (S, 2, 2) m, each in
    element seg_parent): |phi|/|grad phi| at each segment's quarter points and midpoint (one Newton step towards the
    curve); O(h^2). Stage 3 amendment 5."""
    t = np.array([0.25, 0.5, 0.75])
    pts = ends[:, None, 0] + t[None, :, None]*(ends[:, None, 1] - ends[:, None, 0])        # (S, 3, 2)
    elems = np.repeat(seg_parent, 3)
    f, g = _p2_value_gradient(space, phi, elems, pts.reshape(-1, 2))
    gn = np.linalg.norm(g, axis=1)
    sag = np.where(gn > 0, np.abs(f)/np.maximum(gn, np.finfo(float).tiny), 0.0)
    return float(sag.max()) if len(sag) else 0.0


def _p2_value_gradient(space, phi, elems, q):
    """phi and grad phi of the P2 field at points q (P, 2), each on its element's quadratic (elems (P,))."""
    V = space.vertices[elems]
    Jinv = np.linalg.inv(np.stack([V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]], axis=2))
    dlam = space.lambda_gradients[elems]
    coef = phi[space.space.cells[elems]]
    l12 = np.einsum("pab,pb->pa", Jinv, q - V[:, 0])
    lam = np.stack([1 - l12[:, 0] - l12[:, 1], l12[:, 0], l12[:, 1]], axis=1)
    N = np.concatenate([lam*(2*lam - 1)] + [4*lam[:, [i]]*lam[:, [j]] for i, j in _p2.LOCAL_EDGES], axis=1)
    G = [(4*lam[:, [i]] - 1)*dlam[:, i] for i in range(3)]
    G += [4*(lam[:, [j]]*dlam[:, i] + lam[:, [i]]*dlam[:, j]) for i, j in _p2.LOCAL_EDGES]
    return np.sum(coef*N, axis=1), np.einsum("pk,pkd->pd", coef, np.stack(G, axis=1))


def _wall_sag(space, phi, wall):
    """The largest sag / h of the P2 zero curve from its chords over the segments with both ends within 2 h of the
    wall (0 when none)."""
    _p, _t, seg_parent, seg = space.pieces(phi)
    if not len(seg_parent):
        return 0.0
    ends = space.physical(seg_parent, seg)
    origin = space.coords[wall["dofs"][0, 0]]
    near = np.all(np.abs((ends - origin) @ wall["normal"]) < 2*space.h, axis=1)
    if not near.any():
        return 0.0
    return _largest_sag(space, phi, seg_parent[near], ends[near])/space.h


def _wall_regions(space, phi, wall):
    """The number of inside regions (connected sets of dofs with phi < 0, through the edges of the P2 sub-triangles)
    with a dof on the wall."""
    inside = phi < 0
    tri = space.sub_dofs
    pairs = np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]])
    pairs = pairs[inside[pairs[:, 0]] & inside[pairs[:, 1]]]
    n = len(phi)
    graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    _count, label = connected_components(graph, directed=False)
    wall_dofs = np.unique(wall["dofs"])
    return len(np.unique(label[wall_dofs[inside[wall_dofs]]]))


def _warn_band_radius(space, phi):
    """p2_closest: warn when the Newton band 3 eps exceeds the inside phase's equivalent radius 2 A / L (R for a
    circle). The band then reaches the drop's centre, where the closest point is not unique. Before stage 3's
    amendment 5 the redistanced field was sensitive to rounding there (WB0); since, only a dof exactly at the centre of
    a drop below about 1.5 h can still change with rounding (review WT5)."""
    area, _c, _u, length = space.measures(phi)
    band = _CLOSEST_BAND*_THICKNESS*space.h
    if length > 0 and band > 2*area/length:
        warnings.warn(BAND_RADIUS_WARNING.format(band=band, radius=2*area/length), RuntimeWarning, stacklevel=3)


def _edge_roots(fa, fb, fm):
    """Roots s in [0, 1] of the P2 edge interpolant with end values fa, fb and midpoint value fm."""
    # f(s) = fa (1 - s)(1 - 2s) + fb s (2s - 1) + 4 fm s (1 - s) = A s^2 + B s + C
    A, B, C = 2*fa + 2*fb - 4*fm, -3*fa - fb + 4*fm, fa
    roots = np.roots([A, B, C]) if abs(A) > 1e-14*(abs(B) + abs(C)) else (np.array([-C/B]) if B else np.array([]))
    return sorted(float(r.real) for r in np.atleast_1d(roots) if abs(r.imag) < 1e-12 and -1e-12 <= r.real < 1 - 1e-12)


def contact_points(space, phi):
    """{tag: [(point (2,), wall dof edge index, s)]} of the zero curve on each contact-angle wall."""
    out = {}
    for wall in space.contact_walls:
        found = []
        for e, (a, b, m) in enumerate(wall["dofs"].tolist()):
            for s_ in _edge_roots(phi[a], phi[b], phi[m]):
                found.append((space.coords[a] + s_*(space.coords[b] - space.coords[a]), e, s_))
        out[wall["tag"]] = found
    return out


def _contact_rays(space, phi):
    """At each contact point, the ray leaving the domain through the wall at theta_e: -cos(theta_e) t +
    sin(theta_e) n_w, with t the wall tangent pointing toward the inside phase (W-a, item 2)."""
    rays = []
    for wall in space.contact_walls:
        for point, e, s_ in contact_points(space, phi).get(wall["tag"], []):
            a, b, _m = wall["dofs"][e]
            t = space.coords[b] - space.coords[a]
            t = t/np.linalg.norm(t)
            if phi[b] >= phi[a]:                            # phi falls toward a: the inside lies toward a
                t = -t
            rays.append((point, -wall["cos"]*t + wall["sin"]*wall["normal"]))
    return rays


def apparent_angles(space, phi):
    """{tag: [(point, theta_h)]}: theta_h = arccos(-n . n_w) with n the P2 gradient's direction at the contact point,
    in the boundary element of the wall edge holding it."""
    out = {}
    for wall in space.contact_walls:
        rows = []
        for point, e, _s in contact_points(space, phi).get(wall["tag"], []):
            t = wall["elements"][e]
            V = space.vertices[t]
            l12 = np.linalg.solve(np.stack([V[1] - V[0], V[2] - V[0]], axis=1), point - V[0])
            lam = np.array([1 - l12.sum(), l12[0], l12[1]])
            dl = space.lambda_gradients[t]
            G = [(4*lam[i] - 1)*dl[i] for i in range(3)] + [4*(lam[j]*dl[i] + lam[i]*dl[j]) for i, j in _p2.LOCAL_EDGES]
            g = phi[space.space.cells[t]] @ np.array(G)
            n = g/np.linalg.norm(g)
            rows.append((point.tolist(), float(np.arccos(np.clip(-n @ wall["normal"], -1.0, 1.0)))))
        out[wall["tag"]] = rows
    return out


def _needs_redistancing(space, phi):
    """redistance_when="gradient": True when max | |grad phi| - 1 | over the band |phi| < eps exceeds 0.2."""
    eps = _THICKNESS*space.h
    band = np.abs(space.at_quadrature(phi)) < eps
    if not band.any():
        return True
    g = np.linalg.norm(space.gradient_at_quadrature(phi), axis=2)
    return bool(np.abs(g[band] - 1).max() > _GRADIENT_RANGE)


def _redistance(space, phi, method="geometric", fallbacks=None):
    if method == "p2_closest":
        d, failed = _closest_p2(space, phi, _CLOSEST_BAND*_THICKNESS*space.h)
        if fallbacks is not None:
            fallbacks.append(failed)
    else:
        d = _distance(space.coords, space.segments(phi))
    out = np.where(phi < 0, -d, d)
    if method == "interface_preserving" and INJECT["preserve_interface"]:
        # keep every dof of the sub-triangles the zero contour cuts: the piecewise-linear contour is then unchanged. A
        # value within rounding of 0 counts as cut from both sides, so that its sign, which the unit can turn, decides nothing
        vals = phi[space.sub_dofs]
        cut = space.sub_dofs[(vals.min(axis=1) <= ON_CONTOUR*space.h) & (vals.max(axis=1) >= -ON_CONTOUR*space.h)]
        out[cut] = phi[cut]
    return out + INJECT["redistance_shift"]*space.h


def _choice(value, name, options):
    if not isinstance(value, str) or value not in options:
        raise ValueError(f"{name} must be one of {options}, not {value!r}")
    return value


def _correct_area(space, phi, target):
    """phi + c with the inside area equal to target (secant iteration on c)."""
    def area(c):
        return space.measures(phi + c)[0]
    c0, c1 = 0.0, 1e-3*space.h
    a0, a1 = area(c0) - target, area(c1) - target
    for _ in range(50):
        if abs(a1) <= 1e-13*target or a1 == a0:
            break
        c0, c1, a0 = c1, c1 - a1*(c1 - c0)/(a1 - a0), a1
        a1 = area(c1) - target
    return phi + c1


def _initial_level_set(space, value):
    if callable(value):
        raw = value(space.coords[:, 0], space.coords[:, 1])
        if is_live(raw):
            raise TypeError("initial_level_set: galerkin.level_set takes NumPy values only")
        phi = np.asarray(raw, dtype=float) if np.asarray(raw).dtype.kind in "iuf" else None
    else:
        phi = np.asarray(value, dtype=float) if np.asarray(value).dtype.kind in "iuf" else None
    if phi is None or phi.shape != (space.n2,) or not np.all(np.isfinite(phi)):
        raise ValueError(f"initial_level_set must be finite real values at the {space.n2} P2 dofs (the nodes, then "
                         "the edge midpoints) or a callback (x, y) -> m")
    if not (np.any(phi < 0) and np.any(phi > 0)):
        raise ValueError("initial_level_set must have both phases (values < 0 and > 0)")
    return phi.copy()


# -- advection -----------------------------------------------------------------------------------------------------

def _advection_step(space, phi, u_q, dt):
    """One Crank–Nicolson SUPG step with the quadrature-point velocity u_q (T, Q, 2)."""
    adv = np.einsum("tqd,tqjd->tqj", u_q, space.gradients)                 # u . grad N_j
    speed = np.sqrt(np.max(np.sum(u_q**2, axis=2), axis=1))
    tau = np.where(speed > 0, space.h_element/(2*np.maximum(speed, np.finfo(float).tiny)), 0.0)
    w = space.weights
    weighted = (w[:, :, None]*space.values[None])                          # (T, Q, 6): w N_i
    streamline = (w*tau[:, None])[:, :, None]*adv                          # (T, Q, 6): w tau u . grad N_i
    test = np.swapaxes(weighted + streamline, 1, 2)                         # (T, 6, Q): the SUPG test functions
    mass = space.mass + space.matrix(np.swapaxes(streamline, 1, 2) @ space.values[None])
    transport = space.matrix(test @ adv)
    theta = 0.5 if INJECT["crank_nicolson"] else 1.0
    lhs = (mass/dt + theta*transport).tocsc()
    rhs = (mass/dt - (1 - theta)*transport) @ phi
    return splu(lhs).solve(rhs)


def _velocity_callback(velocity, space):
    if not callable(velocity):
        raise ValueError("advection_velocity must be a callback (x, y, t) -> (..., 2) in m/s")

    def at(t):
        x, y = space.points[..., 0], space.points[..., 1]
        raw = velocity(x, y, t)
        if is_live(raw):
            raise TypeError("advection_velocity: galerkin.level_set takes NumPy values only")
        u = np.asarray(raw)
        if u.dtype.kind not in "iuf":
            raise ValueError("advection_velocity must return real values")
        u = np.broadcast_to(u.astype(float), x.shape + (2,))
        if not np.all(np.isfinite(u)):
            raise ValueError("advection_velocity must be finite")
        return u
    return at


def advect_level_set(mesh, *, time, advection_velocity, initial_level_set, reinitialization_interval=0,
                     area_correction=False, redistancing="geometric",
                     redistance_when="always") -> LevelSetAdvectionResult:
    """Advect a P2 level set in a given velocity, in SI; returns a LevelSetAdvectionResult.

    time: (S+1,) instants in s, uniformly spaced. advection_velocity: a callback (x, y, t) -> (..., 2) m/s, read at the
    middle of each step (Crank–Nicolson). initial_level_set: (N+E,) m at the P2 dofs or a callback (x, y) -> m; both
    phases present. reinitialization_interval: redistance every that many steps (0: never). area_correction: after
    each redistancing, restore the initial inside area by a constant shift. redistancing: "geometric" (every dof gets
    the signed distance; the default) or "interface_preserving" (the dofs of the sub-triangles that the zero contour
    cuts keep their values, so redistancing leaves the contour and the area unchanged) or "p2_closest" (the
    distance to the zero curve of the P2 field itself, by closest-point Newton for dofs within 3 eps of the contour;
    where Newton misses its tolerances by up to a factor 100 the distance blends log-linearly into the polygon
    distance, and beyond that it is the polygon distance, so the field stays continuous; the result counts the dofs
    that blend). redistance_when: "always" (the default) or "gradient", which
    skips a redistancing while max | |grad phi| - 1 | over the band |phi| < eps stays at or below 0.2.
    """
    _refuse(time=time, advection_velocity=advection_velocity, initial_level_set=initial_level_set)
    t, dt = _times(time)
    every = _count(reinitialization_interval, "reinitialization_interval")
    correct = _flag(area_correction, "area_correction")
    method = _choice(redistancing, "redistancing", _REDISTANCING)
    when = _choice(redistance_when, "redistance_when", _REDISTANCE_WHEN)
    space = _Space(mesh)
    phi = _initial_level_set(space, initial_level_set)
    if method == "p2_closest" and every:
        _warn_band_radius(space, phi)
    at = _velocity_callback(advection_velocity, space)
    target = space.measures(phi)[0]
    out, areas, fallbacks = [phi], [target], []
    for step in range(1, len(t)):
        phi = _advection_step(space, phi, at(0.5*(t[step - 1] + t[step])), dt)
        if every and step % every == 0 and (when == "always" or _needs_redistancing(space, phi)):
            phi = _redistance(space, phi, method, fallbacks)
            if correct:
                phi = _correct_area(space, phi, target)
        out.append(phi)
        areas.append(space.measures(phi)[0])
    return LevelSetAdvectionResult(readonly_copy(t), readonly_copy(np.array(out)),
                                   readonly_copy(space.space.edges), readonly_copy(np.array(areas)), tuple(fallbacks))


def redistance_level_set(mesh, *, level_set, redistancing="geometric") -> np.ndarray:
    """The signed distance (N+E,) m to the zero contour of a P2 level set's piecewise-linear interpolant on the
    4 sub-triangles of each triangle (or, with redistancing="p2_closest", to the zero curve of the P2 field), at the
    P2 dofs, with the level set's sign kept. Read-only."""
    _refuse(level_set=level_set)
    method = _choice(redistancing, "redistancing", _REDISTANCING)
    space = _Space(mesh)
    phi = _initial_level_set(space, level_set)
    if method == "p2_closest":
        _warn_band_radius(space, phi)
    return readonly_copy(_redistance(space, phi, method))


# -- two-phase flow ------------------------------------------------------------------------------------------------

def heaviside(phi, eps):
    """The smoothed Heaviside H_eps and its derivative delta_eps."""
    x = np.clip(phi/eps, -1.0, 1.0)
    h = np.where(phi < -eps, 0.0, np.where(phi > eps, 1.0, 0.5*(1 + x + np.sin(np.pi*x)/np.pi)))
    d = np.where(np.abs(phi) <= eps, 0.5/eps*(1 + np.cos(np.pi*x)), 0.0)
    return h, d


class _TwoPhase(_ns_common.NavierStokes):
    """The Taylor–Hood system with quadrature-point density and viscosity, per-component walls and the loads."""
    solver = "Two-phase flow"

    def __init__(self, mesh, walls, slips):
        super().__init__(mesh, 1.0, 1.0, None, None, None)
        nn = np.einsum("qi,qj->qij", self.p2_values, self.p2_values)
        self._nn = nn
        self.fixed_x, self.fixed_y, self.held = self._walls(walls, slips)
        self._resting = None                # the reused path's rest test (see correct); None: the factors decide

    @property
    def at_rest(self):
        """Whether the last state was accepted as a fluid at rest: by the factors' own test after a solve, or, after a
        Newton correction of the reused path (whose factors solve for the correction, not the state), by ``correct``."""
        return super().at_rest if self._resting is None else self._resting

    def _walls(self, walls, slips):
        fixed = [dict(), dict()]
        for tag, value in (walls or {}).items():
            dofs = set()
            for a, b in self.tag_edges(tag, "prescribed_velocity").tolist():
                dofs.update((a, b, self._edge_dof(a, b)))
            dofs = np.array(sorted(dofs), dtype=int)
            values = _stokes.vector_field(value, self.coords[dofs, 0], self.coords[dofs, 1],
                                          f"prescribed_velocity[{tag!r}]")
            for dof, v in zip(dofs.tolist(), values):
                fixed[0].setdefault(dof, float(v[0]))
                fixed[1].setdefault(dof, float(v[1]))
        for tag in slips or ():
            edges = self.tag_edges(tag, "slip_walls")
            ends = self.mesh.nodes[edges]
            d = ends[:, 1] - ends[:, 0]
            if np.all(np.abs(d[:, 0]) <= 1e-12*np.abs(d).max()):
                component = 0                                        # a wall x = const: u_x = 0
            elif np.all(np.abs(d[:, 1]) <= 1e-12*np.abs(d).max()):
                component = 1
            else:
                raise ValueError(f"slip_walls tag {tag!r} must be a straight wall parallel to the x or y axis")
            for a, b in edges.tolist():
                for dof in (a, b, self._edge_dof(a, b)):
                    fixed[component].setdefault(dof, 0.0)
        exterior = all(any(self._edge_dof(a, b) in fixed[c] for c in (0, 1)) for a, b in self.exterior.tolist())
        self.closed = exterior and all(self._edge_dof(a, b) in fixed[0] or self._edge_dof(a, b) in fixed[1]
                                       for a, b in self.exterior.tolist())
        return (np.array(sorted(fixed[0]), dtype=int), np.array(sorted(fixed[1]), dtype=int),
                (fixed[0], fixed[1]))

    def contour_meets(self, tag, phi):
        """Whether the zero curve of the P2 level set phi crosses or touches an edge of the boundary tag."""
        for a, b in self.tag_edges(tag, "slip_walls").tolist():
            fa, fb, fm = phi[a], phi[b], phi[self._edge_dof(a, b)]
            if fa == 0.0 or fb == 0.0 or fa*fb < 0.0:
                return True
            if _edge_roots(fa, fb, fm):
                return True
        return False

    def contact_walls(self, angles):
        """For each contact-angle tag: its edges as (a, b, midpoint) dofs, its outward normal, the boundary element
        of each edge, cos and sin of theta_e."""
        owner = {}
        for t, tri in enumerate(self.mesh.triangles.tolist()):
            for i, j in ((0, 1), (1, 2), (2, 0)):
                owner[tuple(sorted((tri[i], tri[j])))] = t
        walls = []
        for tag, theta in angles.items():
            edges = self.tag_edges(tag, "contact_angle")                   # oriented a -> b, the domain on the left
            d = self.mesh.nodes[edges[0, 1]] - self.mesh.nodes[edges[0, 0]]
            normal = np.array([d[1], -d[0]])/np.linalg.norm(d)
            walls.append({"tag": tag, "normal": normal, "cos": float(np.cos(theta)), "sin": float(np.sin(theta)),
                          "dofs": np.array([[a, b, self._edge_dof(a, b)] for a, b in edges.tolist()], dtype=int),
                          "elements": np.array([owner[tuple(sorted(e))] for e in edges.tolist()], dtype=int)})
        return walls

    def navier_walls(self, navier, wall_velocity):
        """Store each Navier-slip tag's edges (a, b, midpoint dofs), its tangential component and slip length."""
        self.navier = []
        for tag, length in navier.items():
            edges = self.tag_edges(tag, "navier_slip")
            ends = self.mesh.nodes[edges]
            d = ends[:, 1] - ends[:, 0]
            normal = 0 if np.all(np.abs(d[:, 0]) <= 1e-12*np.abs(d).max()) else 1
            tangential = normal if INJECT["slip_on_normal"] else 1 - normal
            dofs = np.array([[a, b, self._edge_dof(a, b)] for a, b in edges.tolist()], dtype=int)
            self.navier.append((dofs, np.linalg.norm(d, axis=1), tangential, float(length),
                                INJECT["wall_velocity_sign"]*float(wall_velocity.get(tag, 0.0))))

    def navier_terms(self, phi, mu_in, mu_out, eps):
        """The matrix and load of sum over Navier walls of int mu(phi)/l_s (u_t - U_t) v_t ds (3-point Gauss per edge,
        the P2 edge basis; mu from the smoothed Heaviside of phi on the edge)."""
        s_ = np.array([0.5 - np.sqrt(0.15), 0.5, 0.5 + np.sqrt(0.15)])
        w_ = np.array([5.0, 8.0, 5.0])/18.0
        N = np.stack([(1 - s_)*(1 - 2*s_), s_*(2*s_ - 1), 4*s_*(1 - s_)], axis=1)          # (3 points, 3 dofs)
        rows, cols, vals = [], [], []
        load = np.zeros(2*self.n2)
        for dofs, lengths, comp, ls_, U in self.navier:
            phi_q = phi[dofs] @ N.T                                                         # (E, 3)
            heavy = heaviside(phi_q, eps)[0]
            beta = INJECT["slip_coefficient_scale"]*(mu_out + (mu_in - mu_out)*(1 - heavy))/ls_
            wq = beta*lengths[:, None]*w_[None]                                              # (E, 3)
            local = np.einsum("eq,qi,qj->eij", wq, N, N)
            g = dofs + comp*self.n2
            rows.append(np.repeat(g, 3, axis=1).ravel())
            cols.append(np.tile(g, (1, 3)).ravel())
            vals.append(local.ravel())
            if U:
                load += np.bincount(g.ravel(), weights=(U*np.einsum("eq,qi->ei", wq, N)).ravel(),
                                    minlength=2*self.n2)
        matrix = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                               shape=(2*self.n2, 2*self.n2))
        return matrix, load

    def marangoni_load(self, space, phi, sigma_q, eps, delta_q, normal_q):
        """The split surface-tension load of a variable sigma (T, Q): the band mean sigma_bar through the balanced
        load, the rest through the Laplace–Beltrami form, which adds no net force. Returns (load, sigma_bar)."""
        g = np.linalg.norm(space.gradient_at_quadrature(phi), axis=2)
        w = space.weights*delta_q*g
        if not np.any(w > 0):
            return np.zeros(2*self.n2), 0.0
        sigma_bar = float(np.sum(w*sigma_q)/np.sum(w))
        rest = INJECT["marangoni_sign"]*(sigma_q - sigma_bar)
        load = self.balanced_load(space, phi, sigma_bar, eps)
        cells = space.space.cells
        for d in range(2):
            proj = np.stack([(1.0 if d == c else 0.0) - normal_q[..., d]*normal_q[..., c] for c in range(2)], axis=-1)
            local = np.einsum("tq,tqc,tqic->ti", -space.weights*delta_q*rest, proj, space.gradients)
            load += np.bincount((cells + d*self.n2).ravel(), weights=local.ravel(), minlength=2*self.n2)
        return load, sigma_bar

    # The element integrals below are batched matrix products over the quadrature points (the same sums as the
    # einsum forms of galerkin's Navier–Stokes system, in a faster order).
    def exterior_edges(self):
        """The exterior edges' velocity dofs (B, 3) (two ends, midpoint), lengths (B,) and outward normals (B, 2)."""
        dofs, _values, _points, length, normal = self._edge_basis(self.exterior)
        return dofs, length, normal

    def set_phase(self, rho_q, mu_q):
        self.weights_rho = self.weights*rho_q
        weighted = self.weights_rho[:, :, None]*self.p2_values[None]                      # (T, Q, 6)
        mass = np.swapaxes(weighted, 1, 2) @ self.p2_values[None]
        self.M = self._matrix({(0, 0): mass, (1, 1): mass})
        wm = (self.weights*mu_q)[:, :, None]
        g = self.gradients                                                                  # (T, Q, 6, 2)
        gx, gy = g[..., 0], g[..., 1]
        xx, yy = np.swapaxes(wm*gx, 1, 2) @ gx, np.swapaxes(wm*gy, 1, 2) @ gy
        xy = np.swapaxes(wm*gx, 1, 2) @ gy                                                  # int mu dNi/dx dNj/dy
        gg = xx + yy
        # blocks (c, d): mu (delta_cd grad Ni . grad Nj + dNi/dx_d dNj/dx_c)
        self.A = self._matrix({(0, 0): gg + xx, (1, 1): gg + yy, (0, 1): np.swapaxes(xy, 1, 2),
                               (1, 0): xy})

    def oseen(self, u):
        """C(w) with w = u: entries int rho N_i (w . grad N_j), the same on both velocity components."""
        cells = self.space.cells
        w = np.stack([self.p2_values @ u[:self.n2][cells].T, self.p2_values @ u[self.n2:][cells].T], axis=-1)
        w = np.swapaxes(w, 0, 1)                                                            # (T, Q, 2)
        adv = np.einsum("tqd,tqjd->tqj", w, self.gradients)
        local = np.swapaxes(self.weights_rho[:, :, None]*self.p2_values[None], 1, 2) @ adv
        return self._matrix({(0, 0): local, (1, 1): local})

    def newton_part(self, u):
        """N(u): entries int rho N_i N_j du_c/dx_d."""
        cells = self.space.cells
        uc = np.stack([u[:self.n2][cells], u[self.n2:][cells]], axis=-1)                     # (T, 6, 2)
        grad = np.einsum("tqid,tic->tqcd", self.gradients, uc)
        weighted = self.weights_rho[:, :, None]*self.p2_values[None]
        blocks = {}
        for c in range(2):
            for d in range(2):
                blocks[c, d] = np.swapaxes(weighted*grad[..., c, d][..., None], 1, 2) @ self.p2_values[None]
        return self._matrix(blocks)

    def loads(self, rho_q, gravity, sigma, delta_q, normal_q):
        out = np.zeros(2*self.n2)
        cells = self.space.cells
        for d in range(2):
            if gravity[d]:
                local = np.einsum("tq,qi->ti", self.weights*rho_q*gravity[d], self.p2_values)
                out += np.bincount((cells + d*self.n2).ravel(), weights=local.ravel(), minlength=2*self.n2)
        if sigma:
            scale = -INJECT["surface_tension_sign"]*sigma*INJECT["delta_scale"]
            w = self.weights*delta_q*scale
            for d in range(2):
                # (I - n n)_{dc} dN_i/dx_c
                proj = np.stack([(1.0 if d == c else 0.0) - normal_q[..., d]*normal_q[..., c] for c in range(2)],
                                axis=-1)                                     # (T, Q, 2)
                local = np.einsum("tq,tqc,tqic->ti", w, proj, self.gradients)
                out += np.bincount((cells + d*self.n2).ravel(), weights=local.ravel(), minlength=2*self.n2)
        return out

    def balanced_load(self, space, phi, sigma, eps):
        """sigma int kappa_h grad I_h . v, I_h the P1 interpolant of 1 - H_eps(phi) on the pressure nodes (on P2 under
        the "indicator_on_p2" injection). With constant kappa it equals sigma kappa B^T I_h, a discrete gradient."""
        out = np.zeros(2*self.n2)
        if not sigma:
            return out
        kappa = space.curvature(phi) if INJECT["exact_curvature"] is None else \
            np.full(space.weights.shape, float(INJECT["exact_curvature"]))
        cells = space.space.cells
        if INJECT["indicator_on_p2"]:
            inside = 1 - heaviside(phi, eps)[0]
            grad_i = np.einsum("tqid,ti->tqd", space.gradients, inside[cells])            # (T, Q, 2)
        else:
            inside = 1 - heaviside(phi[:space.n1], eps)[0]
            grad_i = np.einsum("ta,tad->td", inside[space.mesh.triangles], space.lambda_gradients)[:, None, :]
        w = space.weights*kappa*sigma
        for d in range(2):
            local = np.einsum("tq,tq,qi->ti", w, np.broadcast_to(grad_i[..., d], w.shape), space.values)
            out += np.bincount((cells + d*self.n2).ravel(), weights=local.ravel(), minlength=2*self.n2)
        return out

    def surface_matrix(self, scale, delta_q, normal_q):
        """scale int delta (grad N_j)^T P grad N_i, P = I - n n, on both velocity components (block diagonal)."""
        w = (self.weights*delta_q*scale)[:, :, None]
        g = self.gradients
        tangent = np.stack([-normal_q[..., 1], normal_q[..., 0]], axis=-1)                # P = t t^T in 2D
        gt = np.einsum("tqid,tqd->tqi", g, tangent)                                         # (T, Q, 6)
        local = np.swapaxes(w*gt, 1, 2) @ gt
        return self._matrix({(0, 0): local, (1, 1): local})

    def held_velocity(self):
        n2 = self.n2
        u = np.zeros(2*n2)
        u[self.fixed_x] = [self.held[0][d] for d in self.fixed_x.tolist()]
        u[self.fixed_y + n2] = [self.held[1][d] for d in self.fixed_y.tolist()]
        free = np.setdiff1d(np.arange(2*n2), np.concatenate([self.fixed_x, self.fixed_y + n2]))
        return u, free

    def factor(self, matrix):
        """The factors of the saddle-point system on the free dofs (pressure pinned at node 0 in a closed domain), kept
        for ``step_pressure_errors``."""
        _u, free = self.held_velocity()
        rows = np.arange(self.n1)[1:] if self.closed else np.arange(self.n1)
        bp = self.B[rows]
        self.factors.clear()
        self.factors.append(_saddle_point.Factored(matrix[free][:, free], bp[:, free], None, self.aspect,
                                                   solver=self.solver))
        self._resting = False
        return free, rows

    def correct(self, factored, u, pressure, coefficient, load, history):
        """One Newton correction with the factors of ``factor``: solve J [du; dp] = -R(u, p) on the free dofs. It is not
        judged by itself: the last ones are at the rounding, and the step's residual decides."""
        free, rows = factored
        C = self.oseen(u)
        momentum = coefficient*(self.M @ u) + self.A @ u + C @ u + self.B.T @ pressure - load - history
        du, dp, _ = self.factors[-1].solve(-momentum[free], -(self.B @ u)[rows], accept=False)
        u = u.copy()
        u[free] += du
        p = pressure.copy()
        p[rows] += dp
        if self.closed:
            p -= (self.mean @ p)/self.mean.sum()
        self._resting = self._rests(u, p, coefficient*self.M + self.A + C, load + history, free)
        return u, p

    def _rests(self, u, p, matrix, rhs, free):
        """The factors' rest test (galerkin._saddle_point, Factored._uncertain) at the state (u, p) of the momentum rows
        matrix u + B^T p = rhs: no prescribed motion, and a speed within _REST roundings of the rows' terms over their
        largest velocity coefficient. It decides rest only, never the uncertainty itself."""
        fixed = np.setdiff1d(np.arange(len(u)), free)
        if len(fixed) and np.max(np.abs(u[fixed])) > 0.0:
            return False
        rows = abs(matrix.tocsr()[free])
        largest = rows[:, free].max(axis=1).toarray().ravel()
        terms = rows @ np.abs(u) + abs(self.B.T.tocsr()[free]) @ np.abs(p) + np.abs(rhs[free])
        rounding = np.divide(terms, largest, out=np.zeros(len(free)), where=largest > 0)
        return _saddle_point.resting(float(np.max(np.abs(u))), rounding)

    def solve_step(self, matrix, rhs):
        n2, n1 = self.n2, self.n1
        fixed = np.concatenate([self.fixed_x, self.fixed_y + n2])
        u = np.zeros(2*n2)
        u[self.fixed_x] = [self.held[0][d] for d in self.fixed_x.tolist()]
        u[self.fixed_y + n2] = [self.held[1][d] for d in self.fixed_y.tolist()]
        free = np.setdiff1d(np.arange(2*n2), fixed)
        # a closed domain fixes the pressure only up to a constant and its continuity rows sum to the (zero) boundary
        # flux: pin the pressure at node 0, drop that node's continuity row (implied), then shift to zero mean. A
        # dense mean-value row would fill the LU factors.
        rows = np.arange(n1)[1:] if self.closed else np.arange(n1)
        bp = self.B[rows]
        pressure = np.zeros(n1)
        self._resting = None
        self.factors.clear()
        u[free], pressure[rows], _ = _saddle_point.solve(matrix[free][:, free], bp[:, free], None,
                                                         (rhs - matrix @ u)[free], -(bp @ u), self.aspect, held=u,
                                                         keep=self.factors, solver=self.solver, speed=self.earlier_speed)
        if self.closed:
            pressure -= (self.mean @ pressure)/self.mean.sum()
        return u, pressure, 0.0, free

    def _everywhere(self, estimate):
        """``estimate`` at the free dofs, which differ from Stokes' where walls slip."""
        return estimate

    def step_pressure_errors(self):
        """The estimated errors of the pressure whose residual was evaluated last, by the last solve's factors."""
        factors, out = self.factors.pop(), []
        for _velocity, pressure in (factors.error(self.defect), *factors.samples(self.terms)):
            error = np.zeros(self.n1)
            error[1 if self.closed else 0:] = pressure
            out.append(error - (self.mean @ error)/self.mean.sum() if self.closed else error)
        return out

    def residual(self, u, pressure, multiplier, free, coefficient, load, history):
        """The normalized residual of one time step: momentum at the free velocity dofs, continuity and (closed)
        the gauge, each relative to its own scale (galerkin._flow_residual)."""
        C = self.oseen(u)
        momentum = coefficient*(self.M @ u) + self.A @ u + C @ u + self.B.T @ pressure - load - history
        scale = (coefficient*(abs(self.M) @ np.abs(u)) + abs(self.A) @ np.abs(u) + abs(C) @ np.abs(u)
                 + abs(self.B.T) @ np.abs(pressure) + np.abs(load) + np.abs(history))
        parts = [momentum[free], self.B @ u + (multiplier*self.mean if self.closed else 0.0)]
        scales = [scale[free], abs(self.B) @ np.abs(u) + (abs(multiplier)*self.mean if self.closed else 0.0)]
        if self.closed:
            parts.append(np.array([self.mean @ pressure]))
            scales.append(np.array([self.mean @ np.abs(pressure)]))
        inner = slice(1, None) if self.closed else slice(None)
        self.defect = parts[0], parts[1][inner], 0.0
        self.terms = scales[0], scales[1][inner]
        self.estimate = None
        return _flow_residual.normalized(parts, scales)


def _navier_options(navier_slip, wall_velocity, slip_walls, prescribed_velocity):
    """(slip lengths, wall velocities) checked, or None."""
    if navier_slip is None:
        if wall_velocity is not None:
            raise ValueError("wall_velocity needs navier_slip on the same tags")
        return None
    if not isinstance(navier_slip, Mapping) or not navier_slip:
        raise ValueError("navier_slip must map slip-wall tags to slip lengths (m)")
    slips = set(slip_walls or ())
    prescribed = set(prescribed_velocity or {})
    lengths = {}
    for tag, value in navier_slip.items():
        if tag not in slips or tag in prescribed:
            raise ValueError(f"navier_slip tag {tag!r} must be a slip_walls tag and not a prescribed_velocity tag")
        lengths[tag] = _positive(value, f"navier_slip[{tag!r}]")
    velocities = {}
    if wall_velocity is not None:
        if not isinstance(wall_velocity, Mapping):
            raise ValueError("wall_velocity must map navier_slip tags to tangential speeds (m/s)")
        for tag, value in wall_velocity.items():
            if tag not in lengths:
                raise ValueError(f"wall_velocity tag {tag!r} needs a navier_slip length")
            v = float(value) if np.ndim(value) == 0 and np.isreal(value) else np.nan
            if not np.isfinite(v):
                raise ValueError(f"wall_velocity[{tag!r}] must be a finite real speed (m/s)")
            velocities[tag] = v
    return lengths, velocities


def _contact_options(contact_angle, slip_walls):
    """{tag: theta_e} checked, or None."""
    if contact_angle is None:
        return None
    if not isinstance(contact_angle, Mapping) or not contact_angle:
        raise ValueError("contact_angle must map slip-wall tags to angles in radians")
    out = {}
    for tag, value in contact_angle.items():
        if tag not in set(slip_walls or ()):
            raise ValueError(f"contact_angle tag {tag!r} must be a slip_walls tag")
        theta = float(value) if np.ndim(value) == 0 and np.asarray(value).dtype.kind in "iuf" else np.nan
        if np.pi < theta <= 180.0:
            raise ValueError(f"contact_angle[{tag!r}] = {theta:g} looks like degrees: give radians, 0 < theta < pi")
        if not (0.0 < theta < np.pi):
            raise ValueError(f"contact_angle[{tag!r}] must be in radians, 0 < theta < pi")
        out[tag] = theta
    return out


def _marangoni_options(derivative, reference, temperature):
    """(d sigma/dT, reference temperature, temperature callback) checked, or None."""
    given = [x is not None for x in (derivative, reference, temperature)]
    if not any(given):
        return None
    if not all(given):
        raise ValueError("surface_tension_temperature_derivative, reference_temperature and temperature go together")
    if not callable(temperature):
        raise ValueError("temperature must be a callback (x, y, t) -> K")
    d = float(derivative) if np.ndim(derivative) == 0 and np.isreal(derivative) else np.nan
    if not np.isfinite(d):
        raise ValueError("surface_tension_temperature_derivative must be a finite real number (N/(m K))")
    t_ref = _positive(reference, "reference_temperature")
    return d, t_ref, temperature


def _temperature_at(temperature, points, time, step):
    """The temperature callback's values at the quadrature points (T, Q, 2), checked: an array of the points' shape with
    finite values, or a ValueError naming the callback (a number or a wrong shape gave an IndexError, a NaN a
    singular-matrix error)."""
    try:
        values = np.asarray(temperature(points[..., 0], points[..., 1], time), dtype=float)
    except (TypeError, ValueError) as error:
        raise ValueError(f"time step {step}: temperature(x, y, t) must return real numbers in K: {error}") from error
    if values.shape != points.shape[:-1]:
        raise ValueError(f"time step {step}: temperature(x, y, t) returned shape {values.shape}; it must return an "
                         f"array shaped like x, {points.shape[:-1]} (for a uniform value, np.full_like(x, T))")
    if not np.all(np.isfinite(values)):
        raise ValueError(f"time step {step}: temperature(x, y, t) returned a value that is not finite at "
                         f"{int(np.count_nonzero(~np.isfinite(values)))} point(s)")
    return values


def solve_two_phase_flow(mesh, *, time, initial_level_set, mass_density, dynamic_viscosity, surface_tension,
                         gravitational_acceleration=None, prescribed_velocity=None, slip_walls=None,
                         initial_velocity=None, reinitialization_interval=1,
                         area_correction=False, surface_tension_scheme="explicit", redistancing="geometric",
                         newton_jacobian="exact", surface_tension_force="laplace_beltrami",
                         redistance_when="always", capillary_time_step="refuse", navier_slip=None,
                         wall_velocity=None, surface_tension_temperature_derivative=None, reference_temperature=None,
                         temperature=None, contact_angle=None) -> TwoPhaseFlowResult:
    """Two-phase incompressible flow with a level-set interface and surface tension, in SI; returns a
    TwoPhaseFlowResult.

    time: (S+1,) s, uniformly spaced. initial_level_set: (N+E,) m at the P2 dofs or a callback (x, y) -> m, best a
        signed distance; inside phase phi < 0. mass_density, dynamic_viscosity: pairs (inside, outside) in kg/m^3 and
        Pa s, each > 0. surface_tension: sigma in N/m, >= 0. gravitational_acceleration: (2,) m/s^2 (default None:
        no gravity).
    prescribed_velocity: {tag: (2,) m/s or callback (x, y) -> (..., 2)}, both components (constant in time).
    slip_walls: tags of straight walls parallel to the x or y axis with zero normal velocity and zero tangential
        traction. Boundaries in neither are traction-free.
    initial_velocity: (N+E, 2) m/s or a callback (x, y) -> (..., 2); default 0.
    reinitialization_interval: redistance every that many steps (0: never; default 1). area_correction: restore the
        initial inside area after each redistancing; not for a phase that crosses the boundary, whose area it would put back.
    surface_tension_scheme: "explicit" (the default) or "semi_implicit", which adds
        ``dt sigma int delta_eps (grad(u - u*) P) : (grad v P)`` (P = I - n n, u* the extrapolated velocity that
        moved the interface): the implicit part of the interface displaced by the new velocity; it vanishes when
        u = u*. It delays the growth of spurious currents above the explicit capillary bound and does not stop it:
        keep the step below that bound beyond a few tens of steps.
    redistancing: "geometric" (the default), "interface_preserving" or "p2_closest", as in advect_level_set. "geometric" loses a little area in every
        step, and so more of it the shorter the steps are; a run that lost over 1 % warns. In a closed domain with one drop give area_correction=True
        with it. "interface_preserving" keeps the area and suits a rising bubble and a phase that leaves through an open side. It does not suit
        a drop near rest under strong surface tension (a Laplace number of some 50 and more): a false flow grows there, a finer mesh makes it larger, and
        nothing warns of it.
    redistance_when as there.
    surface_tension_force: "laplace_beltrami" (the default, the form above) or "balanced":
        ``sigma int kappa_h grad I_h . v`` with I_h the P1 interpolant of the inside indicator 1 - H_eps(phi) on the
        pressure nodes and kappa_h the divergence of the L2-projected unit normal. With a constant kappa_h the
        pressure sigma kappa I_h balances it exactly, so a resting circle stays at rest to rounding; the remaining
        spurious currents come from the error of kappa_h, which is first order in h.
    newton_jacobian: "exact" (a new Jacobian every Newton solve; the default) or "reused" (one factorization per step
        at the step's first iterate, Newton corrections with it, a fresh factorization if a correction does not reduce
        the residual tenfold); both stop at the same residual within the same 10 solves.
    capillary_time_step: "refuse" (the default) or "warn". With explicit surface tension a step above the capillary
        bound sqrt(rho_mean h^3 / (2 pi sigma)) (rho_mean the mean of the two densities, h the longest mesh edge)
        grows spurious currents without bound, so it raises ValueError naming the bound; "warn" runs it with a
        RuntimeWarning instead. With surface_tension_scheme="semi_implicit" such a step always warns (the term
        delays the growth, it does not stop it).
    navier_slip: {slip-wall tag: slip length l_s in m, > 0}: the wall keeps zero normal velocity and gains the shear
        stress mu(phi)/l_s (u_t - U_t) on its tangential velocity (Navier slip; mu the smoothed viscosity at the wall).
        wall_velocity: {navier_slip tag: U_t in m/s}, the wall's tangential speed (default 0).
    surface_tension_temperature_derivative, reference_temperature, temperature: Marangoni flow with a prescribed
        temperature. sigma(T) = surface_tension + d sigma/dT (T - reference_temperature), with temperature a callback
        (x, y, t) -> K read at each step's new time. The load is split: the band mean of sigma through the balanced
        force, the rest through the Laplace–Beltrami form (which carries the tangential Marangoni stress and adds no
        net force). A step where sigma <= 0 in the band raises ValueError.
    contact_angle: {slip-wall tag: theta_e in radians, 0 < theta_e < pi, through the inside phase}: the static
        contact angle. The projected normal is fixed at the wall dofs near the interface (n . n_w = -cos theta_e), and
        p2_closest redistancing adds, at each contact point, the ray leaving the domain at theta_e. Not combined with
        the Marangoni options.
    navier_slip, wall_velocity, contact_angle and the Marangoni options need surface_tension_force="balanced" and
    redistancing="p2_closest".
    Raises TwoPhaseFlowConvergenceError when a step's Newton iteration does not reach 1e-10 in 10 solves. Warns
    (AreaChangeWarning) when the smaller of the two phases has lost or gained more than 1 % of its area by the end of the run, not
    counting what crossed the boundary.
    """
    _refuse(time=time, initial_level_set=initial_level_set, mass_density=mass_density,
            dynamic_viscosity=dynamic_viscosity, surface_tension=surface_tension,
            gravitational_acceleration=gravitational_acceleration, prescribed_velocity=prescribed_velocity,
            initial_velocity=initial_velocity, navier_slip=navier_slip, wall_velocity=wall_velocity,
            surface_tension_temperature_derivative=surface_tension_temperature_derivative,
            reference_temperature=reference_temperature, temperature=temperature, contact_angle=contact_angle)
    t, dt = _times(time)
    rho_in, rho_out = _pair(mass_density, "mass_density")
    mu_in, mu_out = _pair(dynamic_viscosity, "dynamic_viscosity")
    sigma = _positive(surface_tension, "surface_tension", allow_zero=True)
    g = np.zeros(2) if gravitational_acceleration is None else np.asarray(gravitational_acceleration)
    if g.dtype.kind not in "iuf" or g.shape != (2,) or not np.all(np.isfinite(g)):
        raise ValueError("gravitational_acceleration must be two finite real components (m/s^2)")
    g = g.astype(float)
    every = _count(reinitialization_interval, "reinitialization_interval")
    correct = _flag(area_correction, "area_correction")
    scheme = _choice(surface_tension_scheme, "surface_tension_scheme", _SURFACE_TENSION_SCHEMES)
    method = _choice(redistancing, "redistancing", _REDISTANCING)
    jacobian = _choice(newton_jacobian, "newton_jacobian", _NEWTON_JACOBIANS)
    force = _choice(surface_tension_force, "surface_tension_force", _SURFACE_TENSION_FORCES)
    when = _choice(redistance_when, "redistance_when", _REDISTANCE_WHEN)
    step_rule = _choice(capillary_time_step, "capillary_time_step", _CAPILLARY_TIME_STEP)
    navier = _navier_options(navier_slip, wall_velocity, slip_walls, prescribed_velocity)
    marangoni = _marangoni_options(surface_tension_temperature_derivative, reference_temperature, temperature)
    angles = _contact_options(contact_angle, slip_walls)
    if angles and marangoni:
        raise ValueError("contact_angle and the Marangoni options are not combined")
    if (navier or marangoni or angles) and (force != "balanced" or method != "p2_closest"):
        raise ValueError("navier_slip, wall_velocity, contact_angle and the Marangoni options need "
                         "surface_tension_force=\"balanced\" and redistancing=\"p2_closest\"")
    if prescribed_velocity is not None and not isinstance(prescribed_velocity, Mapping):
        raise ValueError("prescribed_velocity must map boundary tags to velocities (m/s)")
    if slip_walls is not None and (isinstance(slip_walls, str) or not isinstance(slip_walls, Sequence)):
        raise ValueError("slip_walls must be a list of boundary tags")
    space = _Space(mesh)
    eps = _THICKNESS*space.h
    if eps > 0.1*space.extent:
        raise ValueError(f"the interface thickness 1.5 h = {eps:.3g} m exceeds a tenth of the domain's smaller side; "
                         "refine the mesh")
    phi = _initial_level_set(space, initial_level_set)
    if method == "p2_closest" and every:
        _warn_band_radius(space, phi)
    flow = _TwoPhase(mesh, prescribed_velocity, slip_walls)
    if angles:
        space.contact_walls = flow.contact_walls(angles)
        for tag, theta in angles.items():
            if not _CONFIRMED_ANGLES[0] <= theta <= _CONFIRMED_ANGLES[1]:
                warnings.warn(CONTACT_ANGLE_RANGE_WARNING.format(tag=tag, degrees=np.degrees(theta)), RuntimeWarning,
                              stacklevel=2)
    sagging = list(space.contact_walls) if angles else []

    merging = {wall["tag"]: None for wall in space.contact_walls} if angles else {}
    breaking = {wall["tag"]: wall for wall in space.contact_walls} if angles else {}

    def excess(phi_, wall, found):
        points = len(found.get(wall["tag"], ()))
        regions = _wall_regions(space, phi_, wall)
        return points - 2*regions, points, regions

    # contact points that no inside region accounts for at the start (bubbles of the outside phase on the wall, a film
    # over them) are the baseline; the warning is for more than the fewest so far (bubbles that merge lower it)
    found0 = contact_points(space, phi) if angles else {}
    baseline = {tag: excess(phi, wall, found0)[0] for tag, wall in breaking.items()}

    def warn_break(phi_, time_):
        found = contact_points(space, phi_)
        for tag, wall in list(breaking.items()):
            over, points, regions = excess(phi_, wall, found)
            if over <= max(baseline[tag], 0):
                baseline[tag] = min(baseline[tag], over)
            else:
                del breaking[tag]
                warnings.warn(CONTACT_BREAK_WARNING.format(tag=tag, time=float(time_), points=points,
                                                           regions=regions), RuntimeWarning, stacklevel=3)

    def warn_merge(phi_, time_):
        for tag, before in list(merging.items()):
            after = len(contact_points(space, phi_).get(tag, ()))
            if before is not None and after < before:
                del merging[tag]
                warnings.warn(CONTACT_MERGE_WARNING.format(tag=tag, before=before, after=after, time=float(time_)),
                              RuntimeWarning, stacklevel=3)
            else:
                merging[tag] = after
    warn_merge(phi, t[0])

    def warn_sag(phi_, time_):
        for wall in list(sagging):
            sag = _wall_sag(space, phi_, wall)
            if sag > CONTACT_SAG_LIMIT:
                sagging.remove(wall)
                warnings.warn(CONTACT_SAG_WARNING.format(tag=wall["tag"], sag=sag, time=float(time_)), RuntimeWarning,
                              stacklevel=3)
    unangled = [tag for tag in (slip_walls or ()) if tag not in (angles or {})]

    def warn_new_contacts(phi_, time_):
        crossed = [tag for tag in unangled if flow.contour_meets(tag, phi_)]
        for tag in crossed:
            unangled.remove(tag)
        if crossed:
            warnings.warn(WALL_WITHOUT_ANGLE_WARNING.format(tags=", ".join(repr(tag) for tag in crossed),
                                                           time=float(time_)), RuntimeWarning, stacklevel=3)
    warn_new_contacts(phi, t[0])
    if navier:
        flow.navier_walls(*navier)
        if min(navier[0].values()) < 0.1*space.h:
            warnings.warn(f"a navier_slip length below h/10 = {0.1*space.h:.3g} m is not resolved by the mesh",
                          RuntimeWarning, stacklevel=2)
    n2 = space.n2
    if initial_velocity is None:
        u0 = np.zeros((n2, 2))
    elif callable(initial_velocity):
        u0 = _stokes.vector_field(initial_velocity, space.coords[:, 0], space.coords[:, 1], "initial_velocity")
    else:
        u0 = np.asarray(initial_velocity, dtype=float)
    if u0.shape != (n2, 2) or not np.all(np.isfinite(u0)):
        raise ValueError(f"initial_velocity must be finite ({n2}, 2) values at the P2 dofs or a callback")
    previous_velocity, CONTINUATION["previous_velocity"] = CONTINUATION["previous_velocity"], None
    continued = previous_velocity is not None
    if continued:
        u_before = np.asarray(previous_velocity, dtype=float)
        if u_before.shape != (n2, 2) or not np.all(np.isfinite(u_before)):
            raise ValueError(f"previous_velocity must be finite ({n2}, 2) values at the P2 dofs")
    if sigma:
        bound = float(np.sqrt(0.5*(rho_in + rho_out)*space.h**3/(2*np.pi*sigma)))
        if dt > bound*(1 + 1e-12):
            text = CAPILLARY_TIME_STEP_WARNING.format(dt=dt, bound=bound)
            if scheme == "semi_implicit" or step_rule == "warn":
                warnings.warn(text + (SEMI_IMPLICIT_NOTE if scheme == "semi_implicit" else ""), RuntimeWarning,
                              stacklevel=2)
            else:
                raise ValueError(text + f": use a step of at most {bound:.4g} s, or capillary_time_step=\"warn\" to "
                                 "run it anyway")
    target = space.measures(phi)[0]
    velocities = [np.concatenate([u0[:, 0], u0[:, 1]])]
    if continued:
        velocities.insert(0, np.concatenate([u_before[:, 0], u_before[:, 1]]))
    levels, pressures, finals, fallbacks = [phi], [], [], []
    errors, uncertain = [], None
    contacts = [apparent_angles(space, phi)] if angles else []

    def measure(phi_, u_):
        area, centroid, mean_u, length = space.measures(phi_, np.stack([u_[:n2], u_[n2:]], axis=1))
        circ = 2*np.sqrt(np.pi*area)/length if length > 0 else np.nan
        return area, centroid, mean_u, circ
    stats = [measure(phi, velocities[0])]
    for step in range(1, len(t)):
        # 1. the level set, advected with the extrapolated velocity
        u_prev = velocities[-1]
        fresh = step == 1 and not continued
        u_star = u_prev if fresh else 2*velocities[-1] - velocities[-2]
        u_q = np.stack([np.einsum("qi,ti->tq", space.values, u_star[:n2][space.space.cells]),
                        np.einsum("qi,ti->tq", space.values, u_star[n2:][space.space.cells])], axis=-1)
        phi = _advection_step(space, phi, u_q, dt)
        if every and step % every == 0 and (when == "always" or _needs_redistancing(space, phi)):
            phi = _redistance(space, phi, method, fallbacks)
            if correct:
                phi = _correct_area(space, phi, target)
        # 2. the flow with the new phase
        phi_q = space.at_quadrature(phi)
        heavy, delta = heaviside(phi_q, eps)
        rho_q = rho_out + (rho_in - rho_out)*(1 - heavy)
        mu_q = mu_out + (mu_in - mu_out)*(1 - heavy)
        flow.set_phase(rho_q, mu_q)
        grad = space.gradient_at_quadrature(phi)
        norm = np.linalg.norm(grad, axis=2)
        normal = grad/np.maximum(norm, np.finfo(float).tiny)[..., None]
        sigma_step = sigma
        if marangoni:
            d_sigma, t_ref, temp = marangoni
            pts = space.points
            T_q = _temperature_at(temp, pts, float(t[step]), step)
            sigma_q = sigma + d_sigma*(T_q - t_ref)
            if np.any(sigma_q[delta > 0] <= 0):
                raise ValueError(f"time step {step}: the surface tension sigma(T) is <= 0 in the interface band")
            surface, sigma_step = flow.marangoni_load(space, phi, sigma_q, eps, delta, normal)
            load = flow.loads(rho_q, g, 0.0, delta, normal) + surface
        elif force == "balanced":
            load = flow.loads(rho_q, g, 0.0, delta, normal) + flow.balanced_load(space, phi, sigma, eps)
        else:
            load = flow.loads(rho_q, g, sigma, delta, normal)
        if navier:
            slip_matrix, slip_load = flow.navier_terms(phi, mu_in, mu_out, eps)
            flow.A = flow.A + slip_matrix
            load = load + slip_load
        if scheme == "semi_implicit" and sigma_step:
            implicit = flow.surface_matrix(INJECT["semi_implicit_sign"]*dt*sigma_step, delta, normal)
            flow.A = flow.A + implicit                    # + dt sigma S u in the system ...
            load = load + implicit @ u_star               # ... - dt sigma S u* moved to the right side
        if fresh:
            coefficient, history = 1.0/dt, flow.M @ velocities[-1]/dt
            u = velocities[-1].copy()
        else:
            coefficient = 1.5/dt
            history = flow.M @ (2.0*velocities[-1] - 0.5*velocities[-2])/dt
            u = 2.0*velocities[-1] - velocities[-2]
        flow.earlier_speed = max(float(np.max(np.abs(v))) for v in velocities[-2:])
        residuals, settled = [], _flow_residual.Settled(flow)
        if jacobian == "exact":
            for _ in range(_NEWTON_STEPS):
                C = flow.oseen(u)
                matrix = coefficient*flow.M + flow.A + C + flow.newton_part(u)
                u, pressure, multiplier, free = flow.solve_step(matrix, load + history + C @ u)
                r = flow.residual(u, pressure, multiplier, free, coefficient, load, history)
                residuals.append(r)
                if r <= _TOLERANCE and settled(u):
                    break
            converged = residuals[-1] <= _TOLERANCE
        else:
            # Newton corrections from the extrapolated iterate (with its walls' values) and the last pressure, all with
            # the Jacobian factorized at that iterate; a fresh factorization if a correction contracts less than 10x
            held, free = flow.held_velocity()
            fixed = np.setdiff1d(np.arange(2*n2), free)
            u = u.copy()
            u[fixed] = held[fixed]
            pressure = pressures[-1].copy() if pressures else np.zeros(flow.n1)
            factored = flow.factor(coefficient*flow.M + flow.A + flow.oseen(u) + flow.newton_part(u))
            previous = np.inf
            while len(residuals) < _NEWTON_STEPS:
                u, pressure = flow.correct(factored, u, pressure, coefficient, load, history)
                residuals.append(flow.residual(u, pressure, 0.0, free, coefficient, load, history))
                if residuals[-1] <= _TOLERANCE and settled(u) or INJECT["reused_single_solve"]:
                    break
                if residuals[-1] > 0.1*previous:          # slow contraction: a fresh Jacobian at this iterate
                    factored = flow.factor(coefficient*flow.M + flow.A + flow.oseen(u) + flow.newton_part(u))
                previous = residuals[-1]
            converged = residuals[-1] <= _TOLERANCE or INJECT["reused_single_solve"]
        if not converged:
            raise TwoPhaseFlowConvergenceError(
                f"time step {step} (t = {t[step]:.6g} s): no convergence in {_NEWTON_STEPS} Newton solves (normalized "
                f"residual {residuals[-1]:.3e}); a smaller time step may help", step, residuals)
        if not settled.usable:
            raise TwoPhaseFlowConvergenceError(
                f"time step {step} (t = {t[step]:.6g} s): no convergence in {_NEWTON_STEPS} Newton solves: "
                f"{settled.shortfall}; a smaller time step may help", step, residuals)
        velocities.append(u)
        pressures.append(pressure)
        estimates = flow.step_pressure_errors()
        errors.append(_pressure_error.largest(estimates))
        local = np.stack([u[:n2][flow.space.cells], u[n2:][flow.space.cells]], axis=-1)
        scales = _pressure_error.element_scales(local, np.einsum("tqid,tic->tqcd", flow.gradients, local), mu_q)
        found = _pressure_error.findings(pressure, estimates, flow.t, mesh.nodes, flow.weights.sum(axis=1), *scales,
                                         (heavy.mean(axis=1) > 0.5).astype(int), ["inside", "outside"])
        if found and (uncertain is None or max(f[1] for f in found) > max(f[1] for f in uncertain[1])):
            uncertain = (step, found)
        levels.append(phi)
        finals.append(residuals[-1])
        stats.append(measure(phi, u))
        if unangled:
            warn_new_contacts(phi, t[step])
        if angles:
            contacts.append(apparent_angles(space, phi))
        if sagging:
            warn_sag(phi, t[step])
        if merging:
            warn_merge(phi, t[step])
        if breaking:
            warn_break(phi, t[step])
    if uncertain is not None:
        _pressure_error.warn("solve_two_phase_flow", uncertain[1], where=f" (worst at time[{uncertain[0]}])", stacklevel=2)
    vel = np.array(velocities[1:] if continued else velocities)
    area = np.array([s[0] for s in stats])
    centroid = np.array([s[1] for s in stats])
    mean_u = np.array([s[2] for s in stats])
    circ = np.array([s[3] for s in stats])
    edges, crossed = flow.exterior_edges(), 0.0
    closed = not any(_passes(flow, edges, u_) for u_ in velocities)
    if not closed:
        upstream = _Upstream(space, edges)
        crossed = sum(upstream.crossed(flow, *levels[k:k + 2], *velocities[k:k + 2], dt) for k in range(len(levels) - 1))
    _warn_area(area, crossed, float(space.area.sum()), corrected=bool(correct and every), closed=closed and bool(every),
               preserving=method == "interface_preserving" or not every)
    frozen = readonly_copy
    return TwoPhaseFlowResult(frozen(t), frozen(np.stack([vel[:, :n2], vel[:, n2:]], axis=-1)),
                              frozen(np.array(pressures)), frozen(np.array(levels)), frozen(space.space.edges),
                              frozen(area), frozen(centroid), frozen(mean_u), frozen(circ), tuple(finals),
                              frozen(np.array(errors)), tuple(fallbacks), tuple(contacts))
