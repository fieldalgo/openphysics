# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cohesive-zone delamination of 3D elastic bodies on ten-node tetrahedra, in SI units (small strain, quasi-static).

Two tagged surfaces of one ``QuadraticMesh3D`` lie on each other, triangle on triangle, with separate node
numbers. Each pair of six-node triangles is a zero-thickness interface element. Its separation, in m, is
``[sliding 1, sliding 2, opening]``: the displacement of the upper side less that of the lower side along two
unit tangents and the unit normal of the element (``interface_axes``), the normal pointing from the lower body
into the upper one. The traction acts at the three edge midpoints, each with a third of the area: the corner
shape functions of a six-node triangle integrate to zero, so this is its nodal (Newton-Cotes) rule.

``CohesiveLaw3D`` is the bilinear mixed-mode law of ``galerkin.cohesive_zone2d`` with the length of the sliding
vector in place of the sliding: one initial stiffness K, onset and final separations from the strengths and the
Benzeggagh-Kenane toughness G_Ic + (G_IIc - G_Ic) B^eta, with B = sliding^2 / (sliding^2 + <opening>^2), and
damage that never heals. Modes II and III are not told apart. A closed damaged point keeps the undamaged normal
stiffness (penalty contact, smoothed over |opening| < 0.01 N/K).

The load is a pattern of nodal forces times an unknown force P; each step prescribes a weighted sum of
displacements. Newton's method, substeps, a solve with the damage held fixed and a dissipation-controlled
fallback are those of the 2D module.

Limits: straight-sided P2 tetrahedra, isotropic linear elastic regions, small displacements and rotations,
homogeneous supports, a direct solver, no friction, rate effects or fatigue, NumPy values only.
See docs/packages/galerkin/cohesive_zone3d.md.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp

from ._cohesive import (CohesiveConvergenceError, LoadPath, cohesive_scalar, evaluate_law, law_parameters,
                        rigid_motions, warn_of_coarse_interface, warn_of_unseen_crack, warn_of_work_defect)
from ._matched_faces3d import matched_surface_pairs
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._quadratic_bulk3d import QuadraticBulk
from .core.checks import contains_live
from .mesh3d import OUTWARD_FACES, Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["CohesiveLaw3D", "CohesiveZone3DResult", "CohesiveConvergenceError", "solve_cohesive_zone_3d",
           "split_mesh_at_interface"]


def _scalar(name, value, **rule):
    return cohesive_scalar(name, value, "cohesive_zone3d", **rule)


@dataclass(frozen=True, kw_only=True)
class CohesiveLaw3D:
    """Bilinear mixed-mode cohesive law with irreversible damage (see the module docstring).

    cohesive_stiffness K (Pa/m): initial traction per unit separation in every direction;
    cohesive_normal_strength N and cohesive_shear_strength S (Pa): peak tractions in pure opening and pure
    sliding; mode_i_fracture_energy G_Ic and mode_ii_fracture_energy G_IIc (N/m, J/m^2): areas under the
    pure-mode curves, G_IIc for sliding in any tangent direction; mixed_mode_exponent eta >= 1 of the
    Benzeggagh-Kenane criterion. Each mode needs 2 G_c / strength > strength / K (softening after the peak).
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
        for mode, strength, energy in (("I", self.cohesive_normal_strength, self.mode_i_fracture_energy),
                                       ("II", self.cohesive_shear_strength, self.mode_ii_fracture_energy)):
            if not 2 * energy / strength > strength / self.cohesive_stiffness:
                raise ValueError(f"mode {mode}: the final separation 2 G_c / strength must exceed the onset "
                                 "separation strength / cohesive_stiffness")

    def evaluate(self, *, interface_separation, damage):
        """Traction, damage and tangent at separations [sliding 1, sliding 2, opening] (P, 3) in m.

        damage (P,) is the damage history before this state; the returned damage is max(history, damage of
        this separation). Returns (interface_traction (P, 3) Pa, damage (P,), tangent (P, 3, 3) Pa/m, the
        derivative of the traction with respect to the separation).
        """
        return evaluate_law(self, interface_separation, damage, 3)


@dataclass(frozen=True)
class CohesiveZone3DResult(ResultSurface):
    """Load steps of ``solve_cohesive_zone_3d`` (S steps, E interface elements, 3 points each).

    Element e is row e of ``mesh.tagged_faces[lower tag]``; its points are the midpoints of the edges 01, 12, 20
    of that row. control_displacement (S,): c . u. force (S,): the load factor P in N.
    load_point_displacement (S,): f . u, the displacement work-conjugate to P. damage (S, E, 3) at the points;
    mean_damage (S, E) their mean. delaminated_area (S,): interface area with damage 1 (the initial damage
    included); process_zone_area (S,): area with 0 < damage < 1. Energies (S,) in J: dissipated_energy by the
    damage, external_work of the load, strain_energy of the bodies and the elastic interface.
    softening_zone_element_count (S,): the fewest interface elements across the zone where the traction falls to zero
    in any substep of the step, a real number; 0 if the zone is shorter than an element, inf while nothing softens.
    iteration_count, substep_count, dissipation_control_substep_count (S,): Newton iterations of the step, its
    displacement-controlled substeps and its arc-length substeps. Last step: displacement (N, 3),
    interface_separation and interface_traction (E, 3, 3), [sliding 1, sliding 2, opening] at each point.
    interface_axes (E, 3, 3): the rows are the two unit tangents and the unit normal of each element.
    """
    UNITS = MappingProxyType({
        "control_displacement": "m", "force": "N", "load_point_displacement": "m", "damage": "1",
        "mean_damage": "1", "delaminated_area": "m^2", "process_zone_area": "m^2", "dissipated_energy": "J",
        "external_work": "J", "strain_energy": "J", "softening_zone_element_count": "1", "iteration_count": "1",
        "substep_count": "1",
        "dissipation_control_substep_count": "1", "displacement": "m", "interface_separation": "m",
        "interface_traction": "Pa", "interface_axes": "1"})
    BASIS = "3d"

    control_displacement: np.ndarray
    force: np.ndarray
    load_point_displacement: np.ndarray
    damage: np.ndarray
    mean_damage: np.ndarray
    delaminated_area: np.ndarray
    process_zone_area: np.ndarray
    dissipated_energy: np.ndarray
    external_work: np.ndarray
    strain_energy: np.ndarray
    softening_zone_element_count: np.ndarray
    iteration_count: np.ndarray
    substep_count: np.ndarray
    dissipation_control_substep_count: np.ndarray
    displacement: np.ndarray
    interface_separation: np.ndarray
    interface_traction: np.ndarray
    interface_axes: np.ndarray


def split_mesh_at_interface(mesh, *, lower_regions, upper_regions, lower_tag="interface_lower",
                            upper_tag="interface_upper"):
    """Duplicate the nodes on the faces two groups of regions share; return (Mesh3D, (lower_tag, upper_tag)).

    lower_regions and upper_regions are lists of names of ``mesh.region_names`` (or one name). Every node of a shared
    face gets a copy, used by the tetrahedra of the upper regions; regions of one group stay joined. The two sides of
    the interface become the face tags lower_tag and upper_tag, row e of one on row e of the other, each wound outward
    from its own body. The other face tags keep their faces, renumbered on the upper side. Tetrahedra of other regions
    may not touch the interface, and the two groups may meet only in shared faces and their nodes. Pass
    ``QuadraticMesh3D.from_mesh`` of the result and the tags to ``solve_cohesive_zone_3d``.
    """
    if not isinstance(mesh, Mesh3D):
        raise TypeError("split_mesh_at_interface takes a galerkin.Mesh3D")
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("the mesh carries no named regions")
    member = {}
    for label, names in (("lower_regions", lower_regions), ("upper_regions", upper_regions)):
        names = [names] if isinstance(names, str) else list(names)
        if not names or len(set(names)) != len(names):
            raise ValueError(f"{label}: one or more different region names")
        for name in names:
            if not isinstance(name, str) or name not in mesh.region_names:
                raise ValueError(f"{label}: {name!r} is not one of the mesh region names {mesh.region_names}")
        member[label] = np.isin(mesh.regions, [mesh.region_names.index(name) for name in names])
    low, up = member["lower_regions"], member["upper_regions"]
    if np.any(low & up) or set(np.atleast_1d(lower_regions)) & set(np.atleast_1d(upper_regions)):
        raise ValueError("lower_regions and upper_regions must not share a region")
    if lower_tag == upper_tag or {lower_tag, upper_tag} & set(mesh.tagged_faces):
        raise ValueError("lower_tag and upper_tag must be two names the mesh does not use as face tags")
    faces = mesh.tets[:, OUTWARD_FACES].reshape(-1, 3)
    owner = np.repeat(np.arange(len(mesh.tets)), 4)
    keys = np.sort(faces, axis=1)
    order = np.lexsort(keys.T[::-1])
    pair = np.flatnonzero(np.all(keys[order[1:]] == keys[order[:-1]], axis=1))
    first, second = order[pair], order[pair + 1]
    flip = up[owner[first]] & low[owner[second]]
    first, second = np.where(flip, second, first), np.where(flip, first, second)
    shared = low[owner[first]] & up[owner[second]]
    first, second = first[shared], second[shared]
    if not len(first):
        raise ValueError("the lower and the upper regions share no face")
    nodes = np.unique(faces[first])
    if np.isin(mesh.tets[~(low | up)], nodes).any():
        raise ValueError("a tetrahedron of a region of neither group touches the interface; not supported")
    if len(np.setdiff1d(np.intersect1d(mesh.tets[low], mesh.tets[up]), nodes)):
        raise ValueError("the lower and the upper regions also meet in a node or an edge of no shared face; "
                         "not supported")
    renumber = np.arange(mesh.num_nodes)
    renumber[nodes] = mesh.num_nodes + np.arange(len(nodes))
    tets = mesh.tets.copy()
    tets[up] = renumber[tets[up]]
    moved = {tuple(f) for f in keys[up[owner]].tolist()}

    def follow(table):
        table = np.asarray(table, dtype=int).reshape(-1, 3)
        on_top = np.array([tuple(f) in moved for f in np.sort(table, axis=1).tolist()], dtype=bool)
        return np.where(on_top[:, None], renumber[table], table) if len(table) else table

    # row e of both sides starts at the same corner; the upper side runs the other way round
    lower = faces[first]
    tags = {tag: follow(f) for tag, f in mesh.tagged_faces.items()}
    if not tags:
        tags["exterior"] = follow(mesh.outward_boundary_faces())
    tags[lower_tag], tags[upper_tag] = lower, renumber[lower[:, [0, 2, 1]]]
    groups = {name: k for k, names in enumerate((lower_regions, upper_regions)) for name in np.atleast_1d(names)}
    kept = {key: f for key, f in mesh.interfaces.items()
            if key[0] not in groups or key[1] not in groups or groups[key[0]] == groups[key[1]]}
    interfaces = {key: renumber[f] if groups.get(key[0]) == 1 else f for key, f in kept.items()}
    return Mesh3D(np.vstack([mesh.nodes, mesh.nodes[nodes]]), tets, regions=mesh.regions.copy(),
                  region_names=list(mesh.region_names), tagged_faces=tags, interfaces=interfaces,
                  interface_names={k: v for k, v in mesh.interface_names.items() if k in interfaces}), \
        (lower_tag, upper_tag)


def _face_areas(mesh, faces):
    p = mesh.nodes[faces[:, :3]]
    return np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1) / 2


def _targets(name, value, mesh):
    """Yield (nodes or None, faces or None, component, value) of a {(node or face tag, component): value} mapping."""
    refuse_tagged_text(name, value)
    if not isinstance(value, Mapping) or not value:
        raise ValueError(f"{name}: a nonempty mapping of (node or face tag, component) to a number")
    for key, entry in value.items():
        if (not (isinstance(key, tuple) and len(key) == 2) or isinstance(key[1], (bool, np.bool_))
                or not isinstance(key[1], (int, np.integer)) or key[1] not in (0, 1, 2)):
            raise ValueError(f"{name}: keys are (node or face tag, component 0, 1 or 2)")
        target, c = key
        number = _scalar(f"{name}[{key!r}]", entry, positive=False)
        if isinstance(target, str):
            if target not in mesh.tagged_faces or not len(mesh.tagged_faces[target]):
                raise ValueError(f"{name}: {target!r} is not a nonempty face tag of the mesh")
            yield None, mesh.tagged_faces[target], int(c), number
        elif (isinstance(target, (int, np.integer)) and not isinstance(target, (bool, np.bool_))
              and 0 <= target < mesh.num_nodes):
            yield int(target), None, int(c), number
        else:
            raise ValueError(f"{name}: node index out of range or not an integer: {target!r}")


def _pattern(name, value, mesh):
    """(3N,) weights; a tag's weight is spread as the consistent nodal forces of a uniform traction."""
    out = np.zeros(3 * mesh.num_nodes)
    for node, faces, c, weight in _targets(name, value, mesh):
        if faces is None:
            out[3 * node + c] += weight
        else:
            area = _face_areas(mesh, faces)
            np.add.at(out, 3 * faces[:, 3:] + c, weight * (area / area.sum())[:, None] / 3)
    return out


def _supports(prescribed_displacement, mesh):
    fixed = np.zeros(3 * mesh.num_nodes, dtype=bool)
    for node, faces, c, number in _targets("prescribed_displacement", prescribed_displacement, mesh):
        if number != 0.0:
            raise ValueError("prescribed_displacement: supports are homogeneous (0.0); load through load_pattern "
                             "and control_pattern")
        fixed[3 * (node if faces is None else np.unique(faces)) + c] = True
    return fixed


def _interface(mesh, cohesive_interface):
    """Aligned lower and upper corner triples in the row order of the lower tag, axes (E, 3, 3) and areas (E,)."""
    if (not isinstance(cohesive_interface, (tuple, list)) or len(cohesive_interface) != 2
            or any(not isinstance(tag, str) for tag in cohesive_interface)):
        raise ValueError("cohesive_interface: a pair of exterior face tags (lower, upper)")
    linear = mesh.linear_mesh
    (_, low, up), = matched_surface_pairs(linear, [tuple(cohesive_interface)], (), "cohesive_interface")
    faces = linear.tagged_faces[cohesive_interface[0]]
    # matched_surface_pairs sorts the pairs by position: back to the rows and corner order of the lower tag
    order = np.lexsort(np.sort(low, axis=1).T)
    rows = np.lexsort(np.sort(faces, axis=1).T)
    lower = np.empty_like(faces)
    upper = np.empty_like(faces)
    lower[rows], upper[rows] = low[order], up[order]
    at = np.argmax(faces[:, :, None] == lower[:, None, :], axis=2)
    lower, upper = np.take_along_axis(lower, at, axis=1), np.take_along_axis(upper, at, axis=1)
    p = linear.nodes[lower]
    e1, e2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    scale = np.max(np.abs(np.stack([e1, e2])), axis=(0, 2))[:, None]
    normal = np.cross(e1 / scale, e2 / scale)
    size = np.linalg.norm(normal, axis=1)
    normal /= size[:, None]                                    # outward from the lower body: into the upper one
    t1 = e1 / scale
    t1 /= np.linalg.norm(t1, axis=1)[:, None]
    axes = np.stack([t1, np.cross(normal, t1), normal], axis=1)
    return lower, upper, axes, size * scale[:, 0] ** 2 / 2


def solve_cohesive_zone_3d(mesh, *, youngs_modulus, poisson_ratio, cohesive_interface, cohesive_law,
                           prescribed_displacement, load_pattern, control_pattern, control_displacement,
                           initial_damage=None, relative_tolerance=1e-8, iteration_limit=30, on_step=None):
    """Quasi-static delamination under a controlled displacement; returns ``CohesiveZone3DResult``.

    mesh: a ``QuadraticMesh3D``. youngs_modulus (Pa) and poisson_ratio: scalars or {region name: value}.
    cohesive_interface: (lower, upper), two face tags whose triangles coincide with independent node numbers;
    the normal points out of the lower body. cohesive_law: ``CohesiveLaw3D``.
    prescribed_displacement: homogeneous supports {(node or face tag, component): 0.0}, components 0, 1, 2.
    load_pattern f and control_pattern c: {(node or face tag, component): weight}, dimensionless; a tag's weight
    is spread like a uniform traction, so its nodal weights sum to the given one. Each step solves equilibrium
    under P f (P in N) with c . u equal to the step's control_displacement (a rising, falling or mixed sequence, m).
    initial_damage: None or (E,) values in [0, 1] per row of ``mesh.tagged_faces[lower]`` (1 for a pre-crack,
    which still resists interpenetration). Newton stops when the residual norm is at most relative_tolerance
    times the larger of the internal and the applied force norms, or at the rounding error of the internal
    forces (four rounding units of the sum of their magnitudes). A step that does not converge raises
    ``CohesiveConvergenceError``, which names it and keeps the result of the steps before it as ``partial``; so does
    a step that separates a part no support holds (``separated``).
    on_step: None or a function called as ``on_step(done, count)`` after each converged step, with the number of converged
    steps and of all steps. What it returns is ignored; what it raises ends the solve and reaches the caller.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("control_displacement", control_displacement), ("initial_damage", initial_damage)):
        refuse_text(name, value)
        if contains_live(value) or (isinstance(value, Mapping) and any(contains_live(v) for v in value.values())):
            raise TypeError(f"{name}: cohesive_zone3d takes NumPy numbers only (JAX/PyTorch values are not supported)")
    if not isinstance(mesh, QuadraticMesh3D):
        raise TypeError("solve_cohesive_zone_3d takes a QuadraticMesh3D (QuadraticMesh3D.from_mesh(mesh)); "
                        "linear tetrahedra are too stiff in bending")
    if not isinstance(cohesive_law, CohesiveLaw3D):
        raise TypeError("cohesive_law: a CohesiveLaw3D")
    rtol = _scalar("relative_tolerance", relative_tolerance)
    refuse_text("iteration_limit", iteration_limit)
    if isinstance(iteration_limit, bool) or not isinstance(iteration_limit, (int, np.integer)) or iteration_limit < 1:
        raise ValueError("iteration_limit: a positive integer")
    steps = np.asarray(control_displacement, dtype=float).reshape(-1)
    if not len(steps) or not np.all(np.isfinite(steps)):
        raise ValueError("control_displacement: a nonempty sequence of finite values in m")
    if on_step is not None and not callable(on_step):
        raise TypeError("on_step: None or a function of (converged steps, all steps)")

    lower, upper, axes, area = _interface(mesh, cohesive_interface)
    n_el, n_dof = len(area), 3 * mesh.num_nodes
    if initial_damage is None:
        start = np.zeros(n_el)
    else:
        start = np.asarray(initial_damage, dtype=float).reshape(-1)
        if start.shape != (n_el,) or not np.all(np.isfinite(start)) or np.any((start < 0) | (start > 1)):
            raise ValueError("initial_damage: one value in [0, 1] per interface element")
    load = _pattern("load_pattern", load_pattern, mesh)
    control = _pattern("control_pattern", control_pattern, mesh)
    free = np.flatnonzero(~_supports(prescribed_displacement, mesh))
    if not np.any(control[free]):
        raise ValueError("control_pattern: acts only on supported components")
    if not np.any(load[free]):
        raise ValueError("load_pattern: acts only on supported components")
    bulk = QuadraticBulk(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio)

    # point 3e + j: the midpoint of edge j of element e, a pair of midpoint nodes, weight area/3
    lo, hi = mesh.lift_faces(lower)[:, 3:].ravel(), mesh.lift_faces(upper)[:, 3:].ravel()
    weight = np.repeat(area / 3, 3)
    rotation = np.repeat(axes, 3, axis=0)
    rows = np.repeat(np.arange(9 * n_el), 6)
    columns = np.concatenate([3 * lo[:, None] + np.arange(3), 3 * hi[:, None] + np.arange(3)], axis=1)
    jump = sp.csr_matrix((np.concatenate([-rotation, rotation], axis=2).ravel(),
                          (rows, np.repeat(columns, 3, axis=0).ravel())), shape=(9 * n_el, n_dof))
    toughness = min(cohesive_law.mode_i_fracture_energy, cohesive_law.mode_ii_fracture_energy)
    path = LoadPath(bulk.stiffness, jump, weight, law_parameters(cohesive_law), load, control, free,
                    np.repeat(start, 3), relative_tolerance=rtol, iteration_limit=int(iteration_limit),
                    point_energy=toughness * weight.min(), area=area,
                    rigid=rigid_motions(np.asarray(mesh.nodes), np.asarray(mesh.tets)),
                    # the points are the midpoints of the edges 01, 12 and 20
                    corners=np.array([[1.0, -1.0, 1.0], [1.0, 1.0, -1.0], [-1.0, 1.0, 1.0]]))
    history, previous = [], 0.0
    for index, target in enumerate(steps):
        try:
            counts = path.advance(index, previous, target)
        except CohesiveConvergenceError as error:
            if history:
                error.partial = _result(history, steps, last, axes)
            raise
        previous, d = target, path.d_hist
        history.append((control @ path.u, path.lam, load @ path.u, d.reshape(n_el, 3),
                        np.sum(weight[d >= 1.0]), np.sum(weight[(d > 0) & (d < 1)]),
                        path.dissipated, path.work, path.strain_energy(), path.across, *counts))
        last = path.u, path.state
        if on_step is not None:
            on_step(index + 1, len(steps))
    warn_of_unseen_crack(path, steps, np.array([row[1] for row in history]), lower, stacklevel=3)
    return _result(history, steps, last, axes)


def _result(history, steps, last, axes):
    """The ``CohesiveZone3DResult`` of the converged steps; ``last`` is (displacement, interface state) after them."""
    u, state = last
    n_el = len(axes)

    def frozen(a, dtype=float):
        a = np.array(a, dtype=dtype)
        a.setflags(write=False)
        return a

    columns = list(zip(*history))
    warn_of_work_defect(steps, columns[7], columns[8], columns[6], stacklevel=4)
    warn_of_coarse_interface(steps, columns[9], stacklevel=4)
    damage = frozen(columns[3])
    return CohesiveZone3DResult(
        *(frozen(c) for c in columns[:3]), damage, frozen(damage.mean(axis=2)),
        *(frozen(c) for c in columns[4:10]), *(frozen(c, int) for c in columns[10:]),
        frozen(u.reshape(-1, 3)), frozen(state[0].reshape(n_el, 3, 3)),
        frozen(state[1].reshape(n_el, 3, 3)), frozen(axes))
