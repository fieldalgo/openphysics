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
solves the bordered system [[K_t, -f], [c, 0]] each iteration (sparse LU of K_t). A step that does not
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
viscous regularisation, NumPy values only. The law and the path solver are those of
``galerkin.cohesive_zone3d`` (``galerkin._cohesive``). See docs/packages/galerkin/cohesive_zone2d.md.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp

from ._cohesive import (CohesiveConvergenceError, LoadPath, cohesive_scalar, evaluate_law, law_parameters,
                        rigid_motions, warn_of_coarse_interface, warn_of_unseen_crack, warn_of_work_defect)
from .core.checks import contains_live, one_of
from .core.triangles import vector_strain
from .mesh import Mesh
from ._mechanics_kernels import (PLANES, constitutive as _constitutive, element_materials as _element_materials,
                                 vector_stiffness as _vector_stiffness)
from ._public import ResultSurface, refuse_tagged_text, refuse_text

__all__ = ["CohesiveLaw2D", "CohesiveInterface2D", "split_mesh_at_interface", "CohesiveZone2DResult",
           "CohesiveConvergenceError", "solve_cohesive_zone_2d"]

_COINCIDENT = 1e-6   # upper and lower edge nodes within this fraction of the edge length


def _scalar(name, value, **rule):
    return cohesive_scalar(name, value, "cohesive_zone2d", **rule)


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
        return evaluate_law(self, interface_separation, damage, 2)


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
    softening_zone_element_count (S,): the fewest interface elements across the zone where the traction falls to zero
    in any substep of the step, a real number; 0 if the zone is shorter than an element, inf while nothing softens.
    iteration_count (S,): Newton iterations of the step (all substeps); substep_count (S,): its
    displacement-controlled substeps; dissipation_control_substep_count (S,): its arc-length substeps.
    displacement (N, 2), interface_separation and interface_traction (E, 2, 2) [sliding, opening]
    at the two points: the last step.
    """
    UNITS = MappingProxyType({
        "control_displacement": "m", "force_per_depth": "N/m", "load_point_displacement": "m", "damage": "1",
        "mean_damage": "1", "delaminated_length": "m", "process_zone_length": "m",
        "dissipated_energy_per_depth": "J/m", "external_work_per_depth": "J/m", "strain_energy_per_depth": "J/m",
        "softening_zone_element_count": "1", "iteration_count": "1", "substep_count": "1",
        "dissipation_control_substep_count": "1", "displacement": "m", "interface_separation": "m",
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
    softening_zone_element_count: np.ndarray
    iteration_count: np.ndarray
    substep_count: np.ndarray
    dissipation_control_substep_count: np.ndarray
    displacement: np.ndarray
    interface_separation: np.ndarray
    interface_traction: np.ndarray
    plane: str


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
    relative_tolerance times the larger of the internal and the applied force norms, or at the rounding
    error of the internal forces (four rounding units of the sum of their magnitudes). A step that does not
    converge, or that separates a part no support holds (``separated``), raises ``CohesiveConvergenceError``.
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
    # separation of point p in rows 2p, 2p + 1: [sliding, opening] = R (u_hi - u_lo)
    jump = sp.csr_matrix((np.concatenate([-rot, rot], axis=2).ravel(),
                          (np.repeat(np.arange(2 * len(weight)), 4), np.repeat(pdofs, 2, axis=0).ravel())),
                         shape=(2 * len(weight), n_dof))

    f_pat = _pattern("load_pattern", load_pattern, mesh, n_dof)
    c_pat = _pattern("control_pattern", control_pattern, mesh, n_dof)
    fixed = _supports(prescribed_displacement, mesh)
    free = np.setdiff1d(np.arange(n_dof), fixed)
    if not np.any(c_pat[free]):
        raise ValueError("control_pattern: acts only on supported components")
    if not np.any(f_pat[free]):
        raise ValueError("load_pattern: acts only on supported components")

    toughness = min(cohesive_law.mode_i_fracture_energy, cohesive_law.mode_ii_fracture_energy)
    path = LoadPath(k_bulk, jump, weight, law_parameters(cohesive_law), f_pat, c_pat, free, np.repeat(d_init, 2),
                    relative_tolerance=rtol, iteration_limit=int(iteration_limit),
                    point_energy=toughness * weight.min(), area=length, corners=np.eye(2),
                    rigid=rigid_motions(np.asarray(mesh.nodes), np.asarray(mesh.triangles)))
    history, previous = [], 0.0
    for index, target in enumerate(steps):
        counts = path.advance(index, previous, target)
        previous, d = target, path.d_hist
        history.append((c_pat @ path.u, path.lam, f_pat @ path.u, d.reshape(n_el, 2),
                        np.sum(weight[d >= 1.0]), np.sum(weight[(d > 0) & (d < 1)]),
                        path.dissipated, path.work, path.strain_energy(), path.across, *counts))
    columns = list(zip(*history))
    warn_of_work_defect(steps, columns[7], columns[8], columns[6], stacklevel=3)
    warn_of_coarse_interface(steps, columns[9], stacklevel=3)
    warn_of_unseen_crack(path, steps, np.array(columns[1]), interface.lower_edges, stacklevel=3)

    def frozen(a, dtype=float):
        a = np.array(a, dtype=dtype)
        a.setflags(write=False)
        return a

    damage = frozen(columns[3])
    return CohesiveZone2DResult(
        *(frozen(c) for c in columns[:3]), damage, frozen(damage.mean(axis=2)),
        *(frozen(c) for c in columns[4:10]), *(frozen(c, int) for c in columns[10:]), frozen(path.u.reshape(-1, 2)),
        frozen(path.state[0].reshape(n_el, 2, 2)), frozen(path.state[1].reshape(n_el, 2, 2)), plane)
