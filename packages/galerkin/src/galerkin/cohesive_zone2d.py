# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cohesive-zone delamination of planar P1 elastic bodies in SI units (small strain, quasi-static).

Zero-thickness interface elements join two regions of one ``galerkin.mesh.Mesh`` whose nodes are
duplicated along the interface (``split_mesh_at_interface`` makes such a mesh from two regions that
share edges). Each interface element is a pair of straight edges, one on the lower side and one on
the upper side, with the same reference coordinates. The displacement jump across it, in the
element's local frame, is the separation: ``[sliding, opening]`` = ``[t . (u_up - u_low),
n . (u_up - u_low)]``, with t along the lower edge and n pointing from the lower region into the
upper one. It is integrated at the two end nodes of the element (Newton-Cotes), each with half the
edge length, which avoids the traction oscillations of Gauss integration with a stiff interface.

Law (``CohesiveLaw2D``): bilinear, mixed mode, with irreversible damage d (Camanho and Davila,
NASA/TM-2002-211737; Turon, Camanho, Costa and Davila, Mech. Mater. 38 (2006) 1072). One initial
stiffness K in opening and sliding. With the equivalent separation lam = sqrt(<opening>^2 +
sliding^2) and the mode mixity B = sliding^2 / lam^2,

    onset   delta_0^2 = N^2/K^2 + (S^2/K^2 - N^2/K^2) B^eta,
    final   delta_f   = (N/K 2 G_Ic/N + (S/K 2 G_IIc/S - N/K 2 G_Ic/N) B^eta) / delta_0,
    damage  d = max over the history of delta_f (lam - delta_0) / (lam (delta_f - delta_0)), clipped to [0, 1],

so that the area under the mixed-mode traction-separation curve, K delta_0 delta_f / 2, is the
Benzeggagh-Kenane toughness G_c(B) = G_Ic + (G_IIc - G_Ic) B^eta (N, S the normal and shear
strengths, eta >= 1 the exponent). Traction: (1 - d) K sliding and (1 - d) K opening + d K c(opening), with
c the closing function: min(opening, 0) (a negative opening, interpenetration, gets the undamaged K: penalty
contact) made C1 over |opening| < CONTACT_BAND N/K, where a damaged point at zero gap carries d K eps/4 (eps the
band half-width). Without the band, faces at nearly zero gap switch between open and closed every Newton
iteration and the iteration cycles.

Solution: a sequence of load steps under a controlled displacement. The load is a pattern of nodal
force weights f (dimensionless) times an unknown load factor P (N/m); the step prescribes c . u = s
for a pattern of weights c (the controlled displacement s, m). With c = f this is load-point
displacement control; with c on the crack mouth it is an indirect (crack-mouth) control that
follows a snap-back of the load-point displacement. Newton's method with the consistent tangent
solves the bordered system [[K_t, -f], [c, 0]] each iteration (sparse LU). A step that does not
converge in ``iteration_limit`` iterations is taken in smaller substeps (the increment halved, converged
substeps kept, the increment doubled again after a success) down to 1/1024 of the step. Below that the
rest of the step, then its half and so on, is tried with the damage held fixed, a convex problem solved by
Newton's method with a line search on its potential, and accepted only where the law leaves every damage value unchanged:
reopening faces that lie inside the closing band makes the plain iteration cycle. Otherwise the
controlled displacement itself snaps back (on a coarse interface mesh one point's failure releases more
energy than the step can take), and the step continues under dissipation control, the arc-length
method of Gutierrez (Commun. Numer. Meth. Eng. 20 (2004) 19) and Verhoosel, Remmers and Gutierrez
(Int. J. Numer. Meth. Eng. 77 (2009) 1290): the constraint (P0 f . u - P f . u0) / 2 = tau fixes the
energy released in the substep, from (u0, P0), and after each such substep Newton tries the step's
control value again. Supports are homogeneous ``prescribed_displacement``.

Energies per metre of depth: ``external_work_per_depth`` is the trapezoidal integral of P d(f . u)
over the substeps; ``strain_energy_per_depth`` the bulk energy plus the elastic interface energy;
``dissipated_energy_per_depth`` integrates (K lam^2 / 2) dd exactly along each point's loading
branch at a fixed mode mixity, taken as the mean of the integrals at the mixity where the point's damage
last grew and at the end of the substep (second order where the mixity changes; the end alone is first
order). At a constant mixity B it equals G_c(B) times the length once a point is fully damaged.

First-stage limits: plane strain or plane stress, isotropic linear elastic regions, straight
interface edges, small displacements and rotations (the local frame is the reference one), no
viscous regularisation, no arc-length method (a snap-back of the controlled displacement itself is
not followed), NumPy values only, no 3D. See docs/packages/galerkin/cohesive_zone2d.md.
"""
from __future__ import annotations

import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .core.checks import contains_live, one_of
from .core.triangles import vector_strain
from .mesh import Mesh
from ._mechanics_kernels import (PLANES, constitutive as _constitutive, element_materials as _element_materials,
                                 vector_stiffness as _vector_stiffness)
from ._public import ResultSurface, refuse_tagged_text, refuse_text

__all__ = ["CohesiveLaw2D", "CohesiveInterface2D", "split_mesh_at_interface", "CohesiveZone2DResult",
           "CohesiveConvergenceError", "solve_cohesive_zone_2d"]

#: halvings of a load step's displacement increment before the dissipation-controlled fallback
MAX_STEP_HALVINGS = 10
#: Newton iterations of a load step solved with the damage held fixed (tried before the dissipation control)
FIXED_DAMAGE_ITERATIONS = 200
#: dissipation-controlled substeps of one load step before CohesiveConvergenceError
MAX_ARC_LENGTH_SUBSTEPS = 2000
#: a dissipation-controlled substep counts only if its damage releases at least this fraction of the energy asked for
RELEASED_FRACTION = 0.1
#: a load step gets a RuntimeWarning when it moves external work minus strain and dissipated energy by more than
#: WORK_BALANCE_WARNING of the energy dissipated so far and by more than WORK_BALANCE_WORK_SHARE of the largest external
#: work up to that step
WORK_BALANCE_WARNING = 0.1
WORK_BALANCE_WORK_SHARE = 0.05
#: half-width of the band, as a fraction of the mode I onset separation N/K, over which the closing
#: (contact) traction of a damaged point is smoothed
CONTACT_BAND = 1e-2
_COINCIDENT = 1e-6   # upper and lower edge nodes within this fraction of the edge length


def _scalar(name, value, *, positive=True, lower=None):
    refuse_text(name, value)
    if contains_live(value):
        raise TypeError(f"{name}: cohesive_zone2d takes NumPy numbers only (JAX/PyTorch values are not supported)")
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise TypeError(f"{name}: a real number")
    v = float(value)
    if not np.isfinite(v) or (positive and v <= 0) or (lower is not None and v < lower):
        raise ValueError(f"{name}: must be finite and {'> 0' if positive else f'>= {lower}'}")
    return v


@dataclass(frozen=True, kw_only=True)
class CohesiveLaw2D:
    """Bilinear mixed-mode cohesive law with irreversible damage (see the module docstring).

    cohesive_stiffness K (Pa/m): initial traction per unit separation, opening and sliding alike;
    cohesive_normal_strength N and cohesive_shear_strength S (Pa): peak tractions in pure opening
    and pure sliding; mode_i_fracture_energy G_Ic and mode_ii_fracture_energy G_IIc (N/m, J/m^2):
    areas under the pure-mode curves; mixed_mode_exponent eta >= 1 of the Benzeggagh-Kenane
    criterion. Each mode needs 2 G_c / strength > strength / K (softening after the peak).
    """
    cohesive_stiffness: float
    cohesive_normal_strength: float
    cohesive_shear_strength: float
    mode_i_fracture_energy: float
    mode_ii_fracture_energy: float
    mixed_mode_exponent: float = 2.0

    def __post_init__(self):
        for name in ("cohesive_stiffness", "cohesive_normal_strength", "cohesive_shear_strength",
                     "mode_i_fracture_energy", "mode_ii_fracture_energy"):
            object.__setattr__(self, name, _scalar(name, getattr(self, name)))
        eta = _scalar("mixed_mode_exponent", self.mixed_mode_exponent)
        if eta < 1:
            raise ValueError("mixed_mode_exponent: must be >= 1")
        object.__setattr__(self, "mixed_mode_exponent", eta)
        k = self.cohesive_stiffness
        for mode, strength, energy in (("I", self.cohesive_normal_strength, self.mode_i_fracture_energy),
                                       ("II", self.cohesive_shear_strength, self.mode_ii_fracture_energy)):
            if not 2 * energy / strength > strength / k:
                raise ValueError(f"mode {mode}: the final separation 2 G_c / strength must exceed the onset "
                                 "separation strength / cohesive_stiffness")

    def evaluate(self, *, interface_separation, damage):
        """Traction, damage and tangent at separations [sliding, opening] (P, 2) in m.

        damage (P,) is the damage history before this state; the returned damage is
        max(history, damage of this separation). Returns (interface_traction (P, 2) Pa, damage (P,),
        tangent (P, 2, 2) Pa/m, the derivative of the traction with respect to the separation).
        """
        refuse_text("interface_separation", interface_separation)
        refuse_text("damage", damage)
        delta = np.asarray(interface_separation, dtype=float).reshape(-1, 2)
        hist = np.asarray(damage, dtype=float).reshape(-1)
        if hist.shape != (len(delta),):
            raise ValueError("damage: one value per separation")
        if not (np.all(np.isfinite(delta)) and np.all(np.isfinite(hist))):
            raise ValueError("interface_separation and damage must be finite")
        if np.any((hist < 0) | (hist > 1)):
            raise ValueError("damage: values in [0, 1]")
        return _law(_parameters(self), delta, hist)[:3]


def _parameters(law):
    """(K, delta_n0, delta_s0, delta_nf, delta_sf, eta) of a CohesiveLaw2D."""
    k = law.cohesive_stiffness
    n0, s0 = law.cohesive_normal_strength / k, law.cohesive_shear_strength / k
    nf = 2 * law.mode_i_fracture_energy / law.cohesive_normal_strength
    sf = 2 * law.mode_ii_fracture_energy / law.cohesive_shear_strength
    return k, n0, s0, nf, sf, law.mixed_mode_exponent


def _closing(n, band):
    """The C1 closing function c(n) of a damaged point's normal traction (1 - d) K n + d K c(n), its slope
    and its potential: min(n, 0), 1 or 0 and n^2/2 + band^2/6 or 0 outside |n| < band; inside
    -(band - n)^2/(4 band), (band - n)/(2 band) and (band - n)^3/(12 band). Exact penalty contact needs
    c = min(n, 0), whose kink makes Newton's method cycle among the contact states of faces at nearly zero
    gap; the C1 band removes it at the price of a closing traction d K band/4 at zero gap."""
    inside = np.abs(n) < band
    low = n <= -band
    gap = band - n
    value = np.where(low, n, np.where(inside, -gap * gap / (4 * band), 0.0))
    slope = np.where(low, 1.0, np.where(inside, gap / (2 * band), 0.0))
    potential = np.where(low, 0.5 * n * n + band * band / 6, np.where(inside, gap ** 3 / (12 * band), 0.0))
    return value, slope, potential


def _law(params, delta, hist, surface_softens=True):
    """(traction, damage, tangent, B, delta_0, delta_f) of the bilinear law at separations (P, 2)."""
    k, n0, s0, nf, sf, eta = params
    s, n = delta[:, 0], delta[:, 1]
    npos = np.maximum(n, 0.0)
    lam2 = s * s + npos * npos
    lam = np.sqrt(lam2)
    safe = lam > 0
    b = np.where(safe, s * s / np.where(safe, lam2, 1.0), 0.0)
    be = b ** eta
    d0 = np.sqrt(n0 * n0 + (s0 * s0 - n0 * n0) * be)
    q = n0 * nf + (s0 * sf - n0 * nf) * be
    df = q / d0
    with np.errstate(divide="ignore", invalid="ignore"):
        trial = np.where(lam > d0, df * (lam - d0) / (np.where(safe, lam, 1.0) * (df - d0)), 0.0)
    trial = np.clip(trial, 0.0, 1.0)
    growing = trial > hist
    d = np.where(growing, trial, hist)
    closing, closing_slope, _ = _closing(n, CONTACT_BAND * n0)
    traction = np.column_stack([(1 - d) * k * s, (1 - d) * k * n + d * k * closing])
    tangent = np.zeros((len(delta), 2, 2))
    tangent[:, 0, 0] = (1 - d) * k
    tangent[:, 1, 1] = (1 - d) * k + d * k * closing_slope
    # a point on the damage surface (trial = history, as after a converged loading step) takes the
    # softening tangent when surface_softens (the start of a dissipation-controlled substep needs it);
    # otherwise the secant one (the elastic predictor of a displacement-controlled step)
    on_surface = (trial >= hist) if surface_softens else growing
    softening = on_surface & (trial > 0.0) & (trial < 1.0) & safe
    if np.any(softening):
        i = np.flatnonzero(softening)
        li, bi, d0i, dfi = lam[i], b[i], d0[i], df[i]
        si, ni = s[i], npos[i]
        dd_dlam = dfi * d0i / (li * li * (dfi - d0i))
        dd_dd0 = dfi * (li - dfi) / (li * (dfi - d0i) ** 2)
        dd_ddf = -d0i * (li - d0i) / (li * (dfi - d0i) ** 2)
        bem1 = bi ** (eta - 1)
        dd0_db = (s0 * s0 - n0 * n0) * eta * bem1 / (2 * d0i)
        ddf_db = ((s0 * sf - n0 * nf) * eta * bem1 - dfi * dd0_db) / d0i
        dd_db = dd_dd0 * dd0_db + dd_ddf * ddf_db
        l4 = li ** 4
        grad = np.column_stack([dd_dlam * si / li + dd_db * 2 * si * ni * ni / l4,
                                dd_dlam * ni / li - dd_db * 2 * si * si * ni / l4])
        damaged = np.column_stack([si, n[i] - closing[i]])    # -d(traction)/dd divided by K
        tangent[i] -= k * damaged[:, :, None] * grad[:, None, :]
    return traction, d, tangent, b, d0, df


def _dissipated(params, d0, df, d_old, d_new):
    """Exact integral of (K lam^2 / 2) dd from d_old to d_new on the loading branch at fixed B (J/m^2)."""
    k = params[0]
    span = df - d0
    return 0.5 * k * d0 * d0 * df * df / span * (1.0 / (df - d_new * span) - 1.0 / (df - d_old * span))


@dataclass(frozen=True, kw_only=True)
class CohesiveInterface2D:
    """Interface elements: matching (E, 2) node pairs on the lower and the upper side.

    ``lower_edges[e]`` and ``upper_edges[e]`` are the same straight edge in the reference
    configuration, end node j of one at end node j of the other. The lower edges belong to
    triangles of the lower body; the separation's normal points from it into the upper body.
    """
    lower_edges: np.ndarray
    upper_edges: np.ndarray

    def __post_init__(self):
        for name in ("lower_edges", "upper_edges"):
            a = np.asarray(getattr(self, name))
            if a.ndim != 2 or a.shape[1] != 2 or not len(a) or a.dtype.kind not in "iu":
                raise ValueError(f"{name}: a nonempty integer (E, 2) array of node indices")
            a = a.astype(int)
            a.setflags(write=False)
            object.__setattr__(self, name, a)
        if self.lower_edges.shape != self.upper_edges.shape:
            raise ValueError("lower_edges and upper_edges must have the same shape")
        if np.intersect1d(self.lower_edges, self.upper_edges).size:
            raise ValueError("a node is on both sides of the interface; duplicate the interface nodes first")


def split_mesh_at_interface(mesh, *, lower_region, upper_region):
    """Duplicate the nodes on the edges shared by two regions; return (mesh, CohesiveInterface2D).

    lower_region and upper_region are names in ``mesh.region_names``. Every node of a shared edge
    gets a copy, used by the triangles of the upper region; triangles of other regions may not touch
    those nodes. Boundary node sets and boundary edges keep the original nodes on the lower side
    and get the copies on the upper side (an edge of an upper triangle is renumbered).
    """
    if not isinstance(mesh, Mesh):
        raise TypeError("split_mesh_at_interface takes a 2D galerkin.mesh.Mesh")
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("the mesh carries no named regions")
    ids = {}
    for label, name in (("lower_region", lower_region), ("upper_region", upper_region)):
        if not isinstance(name, str) or name not in mesh.region_names:
            raise ValueError(f"{label}: one of the mesh region names {mesh.region_names}")
        ids[label] = mesh.region_names.index(name)
    if ids["lower_region"] == ids["upper_region"]:
        raise ValueError("lower_region and upper_region must differ")
    t = mesh.triangles
    lower_t, upper_t = mesh.regions == ids["lower_region"], mesh.regions == ids["upper_region"]

    def edges_of(mask):
        e = np.sort(np.concatenate([t[mask][:, [0, 1]], t[mask][:, [1, 2]], t[mask][:, [2, 0]]]), axis=1)
        return {tuple(x) for x in e.tolist()}

    shared = sorted(edges_of(lower_t) & edges_of(upper_t))
    if not shared:
        raise ValueError("the two regions share no edge")
    nodes = np.unique(np.asarray(shared))
    others = ~(lower_t | upper_t)
    if np.isin(t[others], nodes).any():
        raise ValueError("a triangle of a third region touches the interface; not supported")
    copy = {int(n): len(mesh.nodes) + i for i, n in enumerate(nodes)}
    new_nodes = np.vstack([mesh.nodes, mesh.nodes[nodes]])
    new_t = t.copy()
    up = new_t[upper_t]
    for n, c in copy.items():
        up[up == n] = c
    new_t[upper_t] = up
    lower = np.asarray(shared, dtype=int)
    upper = np.vectorize(copy.get)(lower)
    upper_tri_nodes = set(new_t[upper_t].ravel().tolist())

    def side(n):
        return copy[n] if n in copy else n

    boundary = {}
    for tag, ns in mesh.boundary.items():
        ns = np.asarray(ns, dtype=int)
        extra = [copy[int(n)] for n in ns if int(n) in copy and copy[int(n)] in upper_tri_nodes]
        boundary[tag] = np.concatenate([ns, np.asarray(extra, dtype=int)]) if extra else ns
    ut = new_t[upper_t]
    upper_edge_set = {tuple(e) for e in np.sort(np.concatenate([ut[:, [0, 1]], ut[:, [1, 2]], ut[:, [2, 0]]]),
                                                 axis=1).tolist()}
    boundary_edges = {}
    for tag, es in mesh.boundary_edges.items():
        out = []
        for a, b in np.asarray(es, dtype=int).reshape(-1, 2).tolist():
            moved = (side(a), side(b))
            out.append(list(moved) if tuple(sorted(moved)) in upper_edge_set else [a, b])
        boundary_edges[tag] = np.asarray(out, dtype=int).reshape(-1, 2)
    split = Mesh(new_nodes, new_t, boundary, boundary_edges, mesh.regions.copy(), list(mesh.region_names))
    return split, CohesiveInterface2D(lower_edges=lower, upper_edges=upper)


@dataclass(frozen=True)
class CohesiveZone2DResult(ResultSurface):
    """Load steps of ``solve_cohesive_zone_2d`` (S steps, E interface elements, planar, per metre of depth).

    control_displacement (S,): c . u at each step. force_per_depth (S,): the load factor P, the
    magnitude of the force pattern. load_point_displacement (S,): f . u, the displacement work-conjugate
    to P. damage (S, E, 2): at the two integration points (end nodes) of each element;
    mean_damage (S, E) their mean. delaminated_length (S,): interface length with d = 1 (the
    initial damage included); process_zone_length (S,): length with 0 < d < 1. Energies (S,) in J/m.
    iteration_count (S,): Newton iterations of the step (all substeps); substep_count (S,): its
    displacement-controlled substeps; dissipation_control_substep_count (S,): its arc-length substeps.
    displacement (N, 2), interface_separation and interface_traction (E, 2, 2) [sliding, opening]
    at the two points: the last step.
    """
    UNITS = MappingProxyType({
        "control_displacement": "m", "force_per_depth": "N/m", "load_point_displacement": "m", "damage": "1",
        "mean_damage": "1", "delaminated_length": "m", "process_zone_length": "m",
        "dissipated_energy_per_depth": "J/m", "external_work_per_depth": "J/m", "strain_energy_per_depth": "J/m",
        "iteration_count": "1", "substep_count": "1", "dissipation_control_substep_count": "1", "displacement": "m", "interface_separation": "m",
        "interface_traction": "Pa"})
    BASIS = "planar"
    PER_DEPTH_KIND = "forces and energies"

    control_displacement: np.ndarray
    force_per_depth: np.ndarray
    load_point_displacement: np.ndarray
    damage: np.ndarray
    mean_damage: np.ndarray
    delaminated_length: np.ndarray
    process_zone_length: np.ndarray
    dissipated_energy_per_depth: np.ndarray
    external_work_per_depth: np.ndarray
    strain_energy_per_depth: np.ndarray
    iteration_count: np.ndarray
    substep_count: np.ndarray
    dissipation_control_substep_count: np.ndarray
    displacement: np.ndarray
    interface_separation: np.ndarray
    interface_traction: np.ndarray
    plane: str


class CohesiveConvergenceError(RuntimeError):
    """Newton's method did not converge in a load step after MAX_STEP_HALVINGS halvings."""

    def __init__(self, message, step_index):
        super().__init__(message)
        self.step_index = step_index


def _pattern(name, value, mesh, size):
    """A (2N,) weight vector from {(node, component): weight} or {(boundary_edges tag, component): weight}.

    A tag key spreads its weight over the tag's edges in proportion to length (the consistent nodal
    weights of a uniform distribution), so the weights of the tag sum to the given weight.
    """
    refuse_tagged_text(name, value)
    if not isinstance(value, Mapping) or not value:
        raise ValueError(f"{name}: a nonempty mapping of (node or boundary_edges tag, component) to a weight")
    out = np.zeros(size)
    for key, w in value.items():
        if not (isinstance(key, tuple) and len(key) == 2) or key[1] not in (0, 1) or isinstance(key[1], bool):
            raise ValueError(f"{name}: keys are (node or boundary_edges tag, component 0 or 1)")
        weight = _scalar(f"{name}[{key!r}]", w, positive=False, lower=-np.inf)
        target, c = key
        if isinstance(target, str):
            if target not in mesh.boundary_edges:
                raise ValueError(f"{name}: unknown boundary edge tag {target!r}")
            edges = np.asarray(mesh.boundary_edges[target], dtype=int).reshape(-1, 2)
            if not len(edges):
                raise ValueError(f"{name}: boundary edge tag {target!r} has no edges")
            length = np.linalg.norm(mesh.nodes[edges[:, 1]] - mesh.nodes[edges[:, 0]], axis=1)
            share = np.zeros(len(mesh.nodes))
            np.add.at(share, edges[:, 0], length / 2)
            np.add.at(share, edges[:, 1], length / 2)
            out[c::2] += weight * share / share.sum()
        elif isinstance(target, (int, np.integer)) and not isinstance(target, bool) and 0 <= target < len(mesh.nodes):
            out[2 * int(target) + c] += weight
        else:
            raise ValueError(f"{name}: node index out of range or not an integer: {target!r}")
    return out


def _supports(prescribed_displacement, mesh):
    refuse_tagged_text("prescribed_displacement", prescribed_displacement)
    if not isinstance(prescribed_displacement, Mapping) or not prescribed_displacement:
        raise ValueError("prescribed_displacement: a nonempty mapping of (node or boundary_edges tag, component) "
                         "to 0.0 (supports are homogeneous)")
    fixed = set()
    for key, value in prescribed_displacement.items():
        if not (isinstance(key, tuple) and len(key) == 2) or key[1] not in (0, 1) or isinstance(key[1], bool):
            raise ValueError("prescribed_displacement: keys are (node or boundary_edges tag, component 0 or 1)")
        if _scalar(f"prescribed_displacement[{key!r}]", value, positive=False, lower=-np.inf) != 0.0:
            raise ValueError("prescribed_displacement: supports are homogeneous (0.0) in this first stage; "
                             "load through load_pattern and control_pattern")
        target, c = key
        if isinstance(target, str):
            if target not in mesh.boundary_edges:
                raise ValueError(f"prescribed_displacement: unknown boundary edge tag {target!r}")
            fixed.update(2 * int(n) + c for n in np.unique(mesh.boundary_edges[target]))
        elif isinstance(target, (int, np.integer)) and not isinstance(target, bool) and 0 <= target < len(mesh.nodes):
            fixed.add(2 * int(target) + c)
        else:
            raise ValueError(f"prescribed_displacement: node index out of range or not an integer: {target!r}")
    return np.asarray(sorted(fixed), dtype=int)


def _interface_geometry(mesh, interface):
    p, t = mesh.nodes, mesh.triangles
    lo, up = interface.lower_edges, interface.upper_edges
    if lo.max() >= len(p) or up.max() >= len(p) or lo.min() < 0 or up.min() < 0:
        raise ValueError("interface: node index out of range")
    vec = p[lo[:, 1]] - p[lo[:, 0]]
    length = np.linalg.norm(vec, axis=1)
    if np.any(length <= 0):
        raise ValueError("interface: an edge of zero length")
    if np.any(np.linalg.norm(p[up] - p[lo], axis=2) > _COINCIDENT * length[:, None]):
        raise ValueError("interface: the upper edges must lie on the lower edges (same reference coordinates)")
    tangent = vec / length[:, None]
    normal = np.column_stack([-tangent[:, 1], tangent[:, 0]])
    # orient n away from the lower triangle that holds each lower edge
    owner = {}
    for k, tri in enumerate(t.tolist()):
        for a, b, c in ((tri[0], tri[1], tri[2]), (tri[1], tri[2], tri[0]), (tri[2], tri[0], tri[1])):
            owner.setdefault((min(a, b), max(a, b)), []).append(c)
    sign = np.empty(len(lo))
    for e, (a, b) in enumerate(lo.tolist()):
        third = owner.get((min(a, b), max(a, b)), [])
        third_up = owner.get(tuple(sorted(up[e].tolist())), [])
        if len(third) != 1 or len(third_up) != 1:
            raise ValueError(f"interface element {e}: each side must be an edge of exactly one triangle")
        sign[e] = -1.0 if normal[e] @ (p[third[0]] - p[a]) > 0 else 1.0
    normal *= sign[:, None]
    return tangent, normal, length


def _warn_of_work_defect(steps, work, strain_energy, dissipated, stacklevel):
    """Warn of the load step that breaks the work balance most, if any does by enough (WORK_BALANCE_WARNING).

    Both shares are of what the path has reached by that step, so later steps cannot silence it. The share of the work
    keeps a small step quiet. A first step that already damages the interface moves the balance by
    all it dissipates, however small it is: its trapezoidal work from the origin equals the strain energy."""
    work, dissipated = np.asarray(work, dtype=float), np.asarray(dissipated, dtype=float)
    moved = np.abs(np.diff(work - strain_energy - dissipated, prepend=0.0))
    flagged = ((dissipated > 0) & (moved > WORK_BALANCE_WARNING * dissipated)
               & (moved > WORK_BALANCE_WORK_SHARE * np.maximum.accumulate(np.abs(work))))
    if not flagged.any():
        return
    worst = int(np.argmax(np.where(flagged, moved, 0.0)))
    first = ("; this first step already damages the interface, so begin with a step that stays elastic"
             if worst == 0 else "")
    warnings.warn(f"load step {worst} (control_displacement {float(steps[worst])!r} m) moves external work minus strain "
                  f"and dissipated energy by {100 * moved[worst] / dissipated[worst]:.0f} % of the energy dissipated so "
                  "far: the step is too large for the work integral, or the solution left the loading path; compare the force and the "
                  f"damage with a run in smaller steps{first}", RuntimeWarning, stacklevel=stacklevel)


class _BorderedSolver:
    """Solves [[K + K_i, -f], [r, c]] x = b with SuperLU for one stiffness K, interface pattern and load f, and changing K_i, r and c.

    The pattern keeps the entries of K_i that happen to be zero, so it changes only with that of r and c: the places of the entries
    and the column order are found once for each."""

    def __init__(self, stiffness, rows, cols, free, load):
        stiffness = stiffness.tocsr()[free][:, free].tocoo()
        place = np.full(max(rows.max(), cols.max(), free.max()) + 1, -1)
        place[free] = np.arange(len(free))
        self.taken = (place[rows] >= 0) & (place[cols] >= 0)
        self.size, self.stiffness = len(free) + 1, stiffness.data
        loaded = np.flatnonzero(load)
        self.load = -load[loaded]
        self.rows = np.concatenate([stiffness.row, place[rows[self.taken]], loaded])
        self.cols = np.concatenate([stiffness.col, place[cols[self.taken]], np.full(len(loaded), len(free))])
        self.known = {}

    def _pattern(self, border, corner, columns):
        """(index of each entry's place, row indices, column starts) with the columns at the places ``columns``."""
        last = self.size - 1
        rows = np.concatenate([self.rows, np.full(len(border), last), [last] if corner else []]).astype(int)
        cols = np.concatenate([self.cols, border, [last] if corner else []]).astype(int)
        keys, entry = np.unique(columns[cols] * self.size + rows, return_inverse=True)
        return entry, keys % self.size, np.searchsorted(keys, np.arange(self.size + 1) * self.size)

    def solve(self, interface, row, corner, b):
        border = np.flatnonzero(row)
        key = border.tobytes(), corner != 0.0
        values = np.concatenate([self.stiffness, interface.ravel()[self.taken], self.load, row[border], [corner] if corner else []])
        known = self.known.get(key)
        if known is None:
            entry, indices, starts = self._pattern(border, corner, np.arange(self.size))
            matrix = sp.csc_matrix((np.bincount(entry, weights=values), indices, starts), shape=(self.size, self.size))
            columns = spla.splu(matrix).perm_c.astype(int)
            known = self.known[key] = (columns, *self._pattern(border, corner, columns))
        columns, entry, indices, starts = known
        matrix = sp.csc_matrix((np.bincount(entry, weights=values), indices, starts), shape=(self.size, self.size))
        return spla.splu(matrix, permc_spec="NATURAL").solve(b)[columns]


def solve_cohesive_zone_2d(mesh, *, youngs_modulus, poisson_ratio, plane, interface, cohesive_law,
                           prescribed_displacement, load_pattern, control_pattern, control_displacement,
                           initial_damage=None, relative_tolerance=1e-8, iteration_limit=30):
    """Quasi-static delamination under a controlled displacement; returns ``CohesiveZone2DResult``.

    mesh: a ``galerkin.mesh.Mesh`` with the interface nodes duplicated (``split_mesh_at_interface``).
    youngs_modulus (Pa) and poisson_ratio: scalars or {region name: value}; plane: "strain" or "stress".
    interface: ``CohesiveInterface2D``; cohesive_law: ``CohesiveLaw2D``.
    prescribed_displacement: homogeneous supports {(node or boundary_edges tag, component): 0.0}.
    load_pattern f and control_pattern c: {(node or boundary_edges tag, component): weight}; a tag's
    weight is spread over its edges by length. Each step solves equilibrium under P f with c . u
    equal to the step's control_displacement (an increasing, decreasing or mixed sequence, m).
    initial_damage: None or (E,) values in [0, 1] per interface element (1 for a pre-crack, which
    still resists interpenetration). Newton stops when the residual norm is at most
    relative_tolerance times the larger of the internal and the applied force norms.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("control_displacement", control_displacement), ("initial_damage", initial_damage)):
        refuse_text(name, value)
        if contains_live(value) or (isinstance(value, Mapping) and any(contains_live(v) for v in value.values())):
            raise TypeError(f"{name}: cohesive_zone2d takes NumPy numbers only (JAX/PyTorch values are not supported)")
    if not isinstance(mesh, Mesh):
        raise TypeError("solve_cohesive_zone_2d takes a 2D galerkin.mesh.Mesh")
    one_of(plane, PLANES, "plane")
    if not isinstance(interface, CohesiveInterface2D):
        raise TypeError("interface: a CohesiveInterface2D")
    if not isinstance(cohesive_law, CohesiveLaw2D):
        raise TypeError("cohesive_law: a CohesiveLaw2D")
    rtol = _scalar("relative_tolerance", relative_tolerance)
    refuse_text("iteration_limit", iteration_limit)
    if isinstance(iteration_limit, bool) or not isinstance(iteration_limit, (int, np.integer)) or iteration_limit < 1:
        raise ValueError("iteration_limit: a positive integer")
    steps = np.asarray(control_displacement, dtype=float).reshape(-1)
    if not len(steps) or not np.all(np.isfinite(steps)):
        raise ValueError("control_displacement: a nonempty sequence of finite values in m")

    p, t = mesh.nodes, mesh.triangles
    n_dof = 2 * len(p)
    q = p[t]
    area = 0.5 * ((q[:, 1, 0] - q[:, 0, 0]) * (q[:, 2, 1] - q[:, 0, 1])
                  - (q[:, 2, 0] - q[:, 0, 0]) * (q[:, 1, 1] - q[:, 0, 1]))
    if np.any(~np.isfinite(area)) or np.any(area <= 0):
        raise ValueError("mesh: every triangle must have a positive area")
    used = np.zeros(len(p), bool)
    used[t.ravel()] = True
    if not used.all():
        raise ValueError("mesh contains unused nodes")
    b, dofs = vector_strain(p, t)
    e, nu = _element_materials(mesh, youngs_modulus, poisson_ratio)
    d_mat = _constitutive(np, np.asarray(e, float), np.asarray(nu, float), plane)
    k_bulk = _vector_stiffness(np, b, dofs, d_mat, area, n_dof).to_scipy_array().tocsr()

    tangent, normal, length = _interface_geometry(mesh, interface)
    n_el = len(length)
    if initial_damage is None:
        d_init = np.zeros(n_el)
    else:
        d_init = np.asarray(initial_damage, dtype=float).reshape(-1)
        if d_init.shape != (n_el,) or not np.all(np.isfinite(d_init)) or np.any((d_init < 0) | (d_init > 1)):
            raise ValueError("initial_damage: one value in [0, 1] per interface element")
    # integration points: element e, end j -> point 2e + j, weight L/2, rotation rows (t, n)
    lo = interface.lower_edges.reshape(-1)
    hi = interface.upper_edges.reshape(-1)
    rot = np.repeat(np.stack([tangent, normal], axis=1), 2, axis=0)      # (P, 2, 2)
    weight = np.repeat(length / 2, 2)
    pdofs = np.column_stack([2 * lo, 2 * lo + 1, 2 * hi, 2 * hi + 1])     # (P, 4)
    # B maps the 4 dofs to [sliding, opening]: R (u_hi - u_lo)
    bq = np.concatenate([-rot, rot], axis=2)                              # (P, 2, 4)
    params = _parameters(cohesive_law)

    f_pat = _pattern("load_pattern", load_pattern, mesh, n_dof)
    c_pat = _pattern("control_pattern", control_pattern, mesh, n_dof)
    fixed = _supports(prescribed_displacement, mesh)
    free = np.setdiff1d(np.arange(n_dof), fixed)
    if not np.any(c_pat[free]):
        raise ValueError("control_pattern: acts only on supported components")
    if not np.any(f_pat[free]):
        raise ValueError("load_pattern: acts only on supported components")

    def interface_state(u, hist, surface_softens=True):
        sep = np.einsum("pij,pj->pi", bq, u[pdofs])
        tr, d, tan, bmix, d0, df = _law(params, sep, hist, surface_softens)
        force = np.einsum("pji,pj->pi", bq, tr) * weight[:, None]
        ke = np.einsum("pki,pkl,plj->pij", bq, tan, bq) * weight[:, None, None]
        return sep, tr, d, force, ke, bmix, d0, df

    rows = np.repeat(pdofs, 4, axis=1).ravel()
    cols = np.tile(pdofs, (1, 4)).ravel()

    ff = f_pat[free]

    def internal(u, hist, surface_softens=True):
        state = interface_state(u, hist, surface_softens)
        fi = k_bulk @ u
        np.add.at(fi, pdofs, state[3])
        return fi, state

    bordered = _BorderedSolver(k_bulk, rows, cols, free, ff)

    def newton(u, lam, hist, row_u, row_lam, rhs, limit, predictor_softens):
        """Solve equilibrium with the constraint row_u . u + row_lam P = rhs from (u, P) with the damage
        history ``hist``; return (u, P, state, iterations) or None when not converged in ``limit``."""
        u, lam = u.copy(), float(lam)
        ru = row_u[free]
        for it in range(1, limit + 1):
            fi, state = internal(u, hist, predictor_softens or it > 1)
            r = fi[free] - lam * ff
            g = row_u @ u + row_lam * lam - rhs
            try:
                with np.errstate(all="ignore"):
                    sol = bordered.solve(state[4], ru, row_lam, -np.concatenate([r, [g]]))
            except RuntimeError:
                return None
            if not np.all(np.isfinite(sol)):
                return None
            u[free] += sol[:-1]
            lam += sol[-1]
            fi, state = internal(u, hist)
            r = fi[free] - lam * ff
            scale = max(np.linalg.norm(fi[free]), abs(lam) * np.linalg.norm(ff))
            if np.linalg.norm(r) <= rtol * scale or scale == 0.0:
                return u, lam, state, it
        return None

    def secant_state(u, hist):
        """Interface forces and stiffness with the damage held at ``hist``: secant faces plus the C1 closing."""
        k = params[0]
        sep = np.einsum("pij,pj->pi", bq, u[pdofs])
        value, slope, _ = _closing(sep[:, 1], CONTACT_BAND * params[1])
        tr = (1 - hist)[:, None] * k * sep
        tr[:, 1] += hist * k * value
        tan = np.zeros((len(sep), 2, 2))
        tan[:, 0, 0] = (1 - hist) * k
        tan[:, 1, 1] = (1 - hist) * k + hist * k * slope
        fi = k_bulk @ u
        np.add.at(fi, pdofs, np.einsum("pji,pj->pi", bq, tr) * weight[:, None])
        return fi, np.einsum("pki,pkl,plj->pij", bq, tan, bq) * weight[:, None, None]

    def newton_at_fixed_damage(u, lam, hist, target):
        """Solve c . u = target with the damage held at ``hist``, or None when the solution would add damage.

        With the damage held the potential is convex (the closing slope lies in [0, 1]), and each Newton direction
        descends the potential less the work of the updated load P f . u. A line search on that does not cycle
        where the plain iteration does: a step that opens faces lying inside the closing band. The result counts only if the law, evaluated there, leaves every damage value as it was."""
        u, lam = u.copy(), float(lam)
        ru = c_pat[free]
        du = np.zeros(n_dof)
        fi, ke = secant_state(u, hist)
        for it in range(1, FIXED_DAMAGE_ITERATIONS + 1):
            try:
                with np.errstate(all="ignore"):
                    sol = bordered.solve(ke, ru, 0.0, -np.concatenate([fi[free] - lam * ff, [c_pat @ u - target]]))
            except RuntimeError:
                return None
            if not np.all(np.isfinite(sol)):
                return None
            du[free] = sol[:-1]
            lam += sol[-1]
            size = 1.0
            if it > 1:                                  # the first step meets the constraint; later ones keep it
                def slope_at(a):                        # of the potential less the work of the new load
                    return (secant_state(u + a * du, hist)[0] - lam * f_pat) @ du

                start, end = (fi - lam * f_pat) @ du, slope_at(1.0)
                if abs(end) > 0.5 * abs(start):
                    low, high = 0.0, 1.0
                    while end < 0 and high < 64:
                        low, high = high, 2 * high
                        end = slope_at(high)
                    for _ in range(40):
                        size = 0.5 * (low + high)
                        middle = slope_at(size)
                        if abs(middle) <= 0.1 * abs(start):
                            break
                        low, high = (size, high) if middle < 0 else (low, size)
            u += size * du
            fi, ke = secant_state(u, hist)
            scale = max(np.linalg.norm(fi[free]), abs(lam) * np.linalg.norm(ff))
            if np.linalg.norm(fi[free] - lam * ff) <= rtol * scale or scale == 0.0:
                state = interface_state(u, hist)
                return (u, lam, state, it) if np.array_equal(state[2], hist) else None
        return None

    d_hist = np.repeat(d_init, 2)
    u = np.zeros(n_dof)
    lam = 0.0
    s_prev = 0.0
    work, dissipated = 0.0, 0.0
    out = {k: [] for k in ("control", "force", "lpd", "damage", "delam", "pz", "diss", "work", "energy",
                           "iters", "subs", "arcs")}
    last_state = interface_state(u, d_hist)
    # dissipation increments of the arc-length fallback: from a tenth of one point's pure-mode toughness
    # onset and final separations at the mixity where each point's damage last grew (nan: it never has)
    surface = np.full((len(weight), 2), np.nan)
    point_energy = min(cohesive_law.mode_i_fracture_energy, cohesive_law.mode_ii_fracture_energy) * weight.min()
    tau_min, tau_max = 1e-6 * point_energy, 10.0 * point_energy
    zero_row = np.zeros(n_dof)

    def released(state):
        """(energy the damage growth up to ``state`` dissipates, the points that grew, their final separations)"""
        grew = state[2] > d_hist
        end = np.column_stack([state[6][grew], state[7][grew]])
        start = np.where(np.isnan(surface[grew]), end, surface[grew])
        return float(np.sum(weight[grew] * 0.5 * sum(
            _dissipated(params, *mix.T, d_hist[grew], state[2][grew]) for mix in (start, end)))), grew, end

    def accept(solved):
        nonlocal u, lam, d_hist, work, dissipated, last_state, surface
        new_u, new_lam, state, _ = solved
        energy, grew, end = released(state)
        dissipated += energy
        surface = surface.copy()
        surface[grew] = end
        work += 0.5 * (new_lam + lam) * (f_pat @ new_u - f_pat @ u)
        u, lam, d_hist, last_state = new_u, new_lam, state[2], state

    for index, target in enumerate(steps):
        iters, subs, arcs = 0, 0, 0
        s_cur, ds = s_prev, target - s_prev
        smallest = abs(target - s_prev) / 2 ** MAX_STEP_HALVINGS
        while s_cur != target:
            trial = target if abs(ds) >= abs(target - s_cur) else s_cur + ds
            solved = newton(u, lam, d_hist, c_pat, 0.0, trial, iteration_limit, False)
            if solved is not None:
                accept(solved)
                iters, subs, s_cur = iters + solved[3], subs + 1, trial
                ds *= 2.0
                continue
            ds /= 2.0
            if abs(ds) >= smallest:
                continue
            # reopening faces that lie inside the closing band: no damage grows, but plain Newton cycles
            # in the rest of the step, or, when damage would grow there, in the largest halved part where none does
            trial = target
            solved = newton_at_fixed_damage(u, lam, d_hist, trial)
            while solved is None and abs(trial - s_cur) / 2 >= smallest:
                trial = s_cur + (trial - s_cur) / 2
                solved = newton_at_fixed_damage(u, lam, d_hist, trial)
            if solved is not None:
                accept(solved)
                iters, subs, s_cur, ds = iters + solved[3], subs + 1, trial, target - trial
                continue
            # a snap-back of the controlled displacement itself: dissipation-based arc length until an
            # equilibrium at the target exists from the more damaged state. Its constraint also holds near the
            # origin, where the interface has only unloaded, so a substep counts only if its damage releases
            # the energy asked for; and one that passes the target is not taken, since going back from there
            # would unload a state more damaged than the path's.
            tau = 0.1 * point_energy
            direction = 1.0 if target >= s_prev else -1.0
            s_last = c_pat @ u
            while True:
                if arcs >= MAX_ARC_LENGTH_SUBSTEPS:
                    raise CohesiveConvergenceError(
                        f"load step {index} (control_displacement {target!r} m) did not reach its control value "
                        f"in {MAX_ARC_LENGTH_SUBSTEPS} dissipation-controlled substeps", index)
                solved = newton(u, lam, d_hist, 0.5 * lam * f_pat, -0.5 * (f_pat @ u), tau, iteration_limit, True)
                if (solved is None or released(solved[2])[0] < RELEASED_FRACTION * tau
                        or direction * (c_pat @ solved[0] - target) > 0):
                    tau /= 2.0
                    if tau < tau_min:
                        raise CohesiveConvergenceError(
                            f"load step {index} (control_displacement {target!r} m) did not converge under "
                            "displacement or dissipation control", index)
                    continue
                accept(solved)
                iters, arcs = iters + solved[3], arcs + 1
                tau = min(1.5 * tau, tau_max)
                s_now = c_pat @ u
                rising = direction * (s_now - s_last) > 0
                s_last = s_now
                if rising:                          # not inside the snap-back: try the target itself
                    direct = newton(u, lam, d_hist, c_pat, 0.0, target, iteration_limit, False)
                    if direct is not None:
                        accept(direct)
                        iters, subs, s_cur = iters + direct[3], subs + 1, target
                        break
        s_prev = target
        sep, tr, d = last_state[0], last_state[1], last_state[2]
        k = params[0]
        potential = _closing(sep[:, 1], CONTACT_BAND * params[1])[2]
        iface_energy = np.sum(weight * (0.5 * (1 - d) * k * (sep[:, 0] ** 2 + sep[:, 1] ** 2) + d * k * potential))
        out["control"].append(c_pat @ u)
        out["force"].append(lam)
        out["lpd"].append(f_pat @ u)
        out["damage"].append(d.reshape(n_el, 2))
        out["delam"].append(float(np.sum(weight[d >= 1.0])))
        out["pz"].append(float(np.sum(weight[(d > 0) & (d < 1)])))
        out["diss"].append(dissipated)
        out["work"].append(work)
        out["energy"].append(0.5 * u @ (k_bulk @ u) + iface_energy)
        out["iters"].append(iters)
        out["subs"].append(subs)
        out["arcs"].append(arcs)

    _warn_of_work_defect(steps, out["work"], out["energy"], out["diss"], 3)

    def frozen(a, dtype=float):
        a = np.array(a, dtype=dtype)
        a.setflags(write=False)
        return a

    damage = frozen(out["damage"])
    sep, tr = last_state[0], last_state[1]
    return CohesiveZone2DResult(
        frozen(out["control"]), frozen(out["force"]), frozen(out["lpd"]), damage, frozen(damage.mean(axis=2)),
        frozen(out["delam"]), frozen(out["pz"]), frozen(out["diss"]), frozen(out["work"]), frozen(out["energy"]),
        frozen(out["iters"], int), frozen(out["subs"], int), frozen(out["arcs"], int), frozen(u.reshape(-1, 2)),
        frozen(sep.reshape(n_el, 2, 2)), frozen(tr.reshape(n_el, 2, 2)), plane)
