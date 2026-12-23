# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.cohesive3d``: delamination of the interface between two layers of a ``3d`` component (format 0.3).

The kind connects a document to ``galerkin.cohesive_zone3d.solve_cohesive_zone_3d`` on ten-node tetrahedra: linear
elastic regions, a bilinear mixed-mode cohesive law on every face two groups of regions share, and a sequence of
controlled displacements. The keys are those of ``mechanics.cohesive2d``; two differ:

- ``interface``: ``lower_regions`` and ``upper_regions`` are lists, so that a layer can be drawn in several pieces
  whose edges become mesh edges;
- ``initial_cracks``: pairs of a lower and an upper region whose whole common surface starts with damage 1. The crack
  front is the drawn edge of the pair, so nothing is moved to the mesh.

``supports`` (``fixed``, ``roller``) are taken besides zero ``prescribed_displacement``, as in the other 3D kinds. The
optional ``front`` divides a plane interface into strips across its width and gives the delaminated length of each.

A path that stops keeps its converged steps (``E-PATH-STOPPED``, ``error.partial``).
See docs/packages/simcase/mechanics_cohesive3d.md.
"""

from __future__ import annotations

import json
import time
import warnings

import numpy as np

from . import mechanics3d as m3
from . import mechanics_cohesive2d as c2
from . import mechanics_nonlinear3d as nl
from . import results_common
from . import thermal3d as t3
from . import thermal3d_natural
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

TYPE = "mechanics.cohesive3d"
KIND_NAME = "cohesive3d"
RESULT_FORMAT = "mechanics.cohesive3d-result-v1"
FIELD_LAYOUT = "cohesive3d-p2-regions-v1"
COMPONENTS = nl.COMPONENTS
MATERIAL_KEYS, LAW_KEYS = c2.MATERIAL_KEYS, c2.LAW_KEYS
DEFAULTS, DEFAULT_EXPONENT = c2.DEFAULTS, c2.DEFAULT_EXPONENT
MAXIMUM_STEPS, MAXIMUM_ITERATIONS = c2.MAXIMUM_STEPS, c2.MAXIMUM_ITERATIONS
#: displacement unknowns of the ten-node mesh with the interface nodes twice. The engine factors the whole system in
#: every Newton iteration: 64,000 unknowns took 27 minutes for 24 steps, and memory grows faster than the unknowns
MAXIMUM_UNKNOWNS = 100_000
MAXIMUM_STRIPS = 50
DEFAULT_STRIPS = 5
_SIDES = ("lower_regions", "upper_regions")
_CRACK_KEYS = ("lower_region", "upper_region")
_TAGS = ("interface_lower", "interface_upper")
_LOCAL = ["sliding_1", "sliding_2", "opening"]
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "interface_lower_faces": (None, "interface_face_connectivity", None),
    "interface_upper_faces": (None, "interface_face_connectivity", None),
    "interface_axes": (None, "interface_faces", None),
    "initial_damage": ("initial_damage", "interface_faces", None),
    "control_displacement": ("control_displacement", "steps", None),
    "force": ("force", "steps", None),
    "load_point_displacement": ("load_point_displacement", "steps", None),
    "damage": ("damage", "steps_interface_face_points", None),
    "mean_damage": ("mean_damage", "steps_interface_faces", None),
    "delaminated_area": ("delaminated_area", "steps", None),
    "process_zone_area": ("process_zone_area", "steps", None),
    "dissipated_energy": ("dissipated_energy", "steps", None),
    "external_work": ("external_work", "steps", None),
    "strain_energy": ("strain_energy", "steps", None),
    "softening_zone_element_count": ("softening_zone_element_count", "steps", None),
    "iteration_count": ("iteration_count", "steps", None),
    "substep_count": ("substep_count", "steps", None),
    "dissipation_control_substep_count": ("dissipation_control_substep_count", "steps", None),
    "displacement": ("displacement", "nodes", ["x", "y", "z"]),
    "interface_separation": ("interface_separation", "interface_face_points", _LOCAL),
    "interface_traction": ("interface_traction", "interface_face_points", _LOCAL),
    "strip_edges": ("strip_edges", "strip_edges", None),
    "delaminated_length": ("delaminated_length", "steps_strips", None),
    "delaminated_length_increase": ("delaminated_length_increase", "steps_strips", None),
    "process_zone_length": ("process_zone_length", "steps_strips", None),
}
_INTEGER = c2._INTEGER
_STRIPS = ("strip_edges", "delaminated_length", "delaminated_length_increase", "process_zone_length")
_OWN = ("node_coordinates", "tetrahedra", "tetrahedron_regions", "interface_lower_faces", "interface_upper_faces",
        "initial_damage", *_STRIPS)
_PATTERNS = ("load_pattern", "control_pattern")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def _entry(doc):
    name, p = next(iter(doc.si["physics"].items()))
    return name, p, f"physics.{name}"


# ----------------------------------------------------------------------------- slots

def _slots():
    p = "physics.*{" + TYPE + "}"

    def q(key, quantity=None, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity or key.rsplit(".", 1)[-1],
                "forms": list(forms), **extra}

    def obj(key, form="OBJECT", **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": [form], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           obj("interface", required=True)]
    for side in _SIDES:
        out += [obj(f"interface.{side}", "LIST", required=True),
                {"pattern": f"{p}.interface.{side}[]", "kind": "string"}]
    out += [*[q(f"interface.{key}", required=True) for key in LAW_KEYS],
            q("interface.mixed_mode_exponent", forms=("BD", "AV"), default=DEFAULT_EXPONENT,
              default_reason=f"the engine's default {DEFAULT_EXPONENT}"),
            obj("initial_cracks", "LIST"), obj("initial_cracks[]"),
            *[{"pattern": f"{p}.initial_cracks[].{key}", "kind": "string", "required": True} for key in _CRACK_KEYS],
            obj("supports"), {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(m3.SUPPORT_KINDS)},
            obj("prescribed_displacement"),
            q("prescribed_displacement.*", "prescribed_displacement", ("CO",), components=list(COMPONENTS))]
    for key in _PATTERNS:
        out += [obj(key, required=True), obj(f"{key}.*"),
                *[q(f"{key}.*.{c}", "load_pattern_weight", ("BD", "AV")) for c in COMPONENTS]]
    out += [q("control_displacement", forms=("SL", "TA"), required=True),
            obj("front"), {"pattern": f"{p}.front.growth_axis", "kind": "enum", "values": list(COMPONENTS),
                           "required": True},
            q("front.strip_count", "strip_count", ("BC",), default=DEFAULT_STRIPS,
              default_reason=f"{DEFAULT_STRIPS} strips across the width"),
            q("relative_tolerance", forms=("BD", "AV"), default=DEFAULTS["relative_tolerance"],
              default_reason=f"the engine's default {DEFAULTS['relative_tolerance']}"),
            q("iteration_limit", forms=("BC",), default=DEFAULTS["iteration_limit"],
              default_reason=f"the engine's default {DEFAULTS['iteration_limit']}"),
            refused("plane", f"{TYPE} solves the 3d body; plane is a 2D key"),
            refused("initial_damage", f"{TYPE} starts intact except on the region pairs of initial_cracks"),
            refused("load_factors", f"{TYPE} steps a controlled displacement; give control_displacement"),
            refused("load_path", f"{TYPE} steps a controlled displacement; give control_displacement"),
            refused("traction", f"{TYPE} applies its load through load_pattern; the force is a result"),
            refused("gauge_pressure", f"{TYPE} applies its load through load_pattern; the force is a result"),
            refused("body_force_density", f"{TYPE} takes no body force"),
            refused("force", f"{TYPE} takes no given force; the force is a result (load_pattern, "
                    "control_displacement)"),
            refused("contact", f"{TYPE} keeps the closed faces of its interface from passing through each other; it "
                    "takes no other contact"),
            refused("element_order", f"{TYPE} always solves on ten-node tetrahedra")]
    out += [refused(key, f"{TYPE} is isothermal; it takes no heat") for key in (
        "stress_free_temperature", "prescribed_temperature", "inward_heat_flux", "convection",
        "heat_source_density")]
    out += [refused(key, f"{TYPE} takes it from materials.<m>") for key in MATERIAL_KEYS]
    out += [refused(key, f"{TYPE} takes {key} in interface") for key in (*LAW_KEYS, "mixed_mode_exponent")]
    return tuple(out + nl._overrides({TYPE: list(MATERIAL_KEYS)}))


def _refuse_03(tree):
    """A document of this kind has a version 1 block with one ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes a 3d component")
    return None


# ----------------------------------------------------------------------------- the checks before the mesh

def cohesive_law(p, path):
    """galerkin's ``CohesiveLaw3D`` of the entry, after the 2D kind's checks of the same constants."""
    from galerkin.cohesive_zone3d import CohesiveLaw3D
    law = c2.cohesive_law(p, path)
    return CohesiveLaw3D(**{key: getattr(law, key) for key in (*LAW_KEYS, "mixed_mode_exponent")})


def validate_cohesive3d(doc) -> None:
    _name, p, path, plan, comp = nl._validate_common(
        doc, TYPE, MATERIAL_KEYS, (("supports", "A support"), ("prescribed_displacement", "A prescribed displacement"),
                                   ("load_pattern", "A load pattern"), ("control_pattern", "A control pattern")))
    for mname in set(plan.regions.values()):
        spec = doc.si["materials"][mname]
        if not float(spec["youngs_modulus"]) > 0:
            _refuse("youngs_modulus: expected a positive modulus", f"materials.{mname}.youngs_modulus", "E-DOMAIN")
        if not -1 < float(spec["poisson_ratio"]) < 0.5:
            _refuse("poisson_ratio: must lie in (-1, 0.5)", f"materials.{mname}.poisson_ratio", "E-DOMAIN")
    seen = {}
    for side in _SIDES:
        names, where = p["interface"][side], f"{path}.interface.{side}"
        if not names:
            _refuse(f"{where}: name at least one region", where, "E-KEY-MISSING")
        for region in names:
            if region not in plan.regions:
                _refuse(f"{where}: no region {region!r}; expected one of {sorted(plan.regions)}", where,
                        "E-SELECTION-UNKNOWN")
            if region in seen:
                _refuse(f"{where}: region {region!r} is named twice; a region lies on one side of the interface", where)
            seen[region] = side
    pairs = set()
    for i, crack in enumerate(p.get("initial_cracks") or []):
        for key, side in zip(_CRACK_KEYS, _SIDES):
            if crack[key] not in p["interface"][side]:
                _refuse(f"{path}.initial_cracks[{i}].{key}: {crack[key]!r} is not one of interface.{side} "
                        f"{list(p['interface'][side])}", f"{path}.initial_cracks[{i}].{key}", "E-SELECTION-UNKNOWN")
        pair = tuple(crack[key] for key in _CRACK_KEYS)
        if pair in pairs:
            _refuse(f"{path}.initial_cracks[{i}]: the pair {pair[0]!r}, {pair[1]!r} is given twice",
                    f"{path}.initial_cracks[{i}]")
        pairs.add(pair)
    cohesive_law(p, path)
    for tag, components in (p.get("prescribed_displacement") or {}).items():
        for c, value in components.items():
            if float(value) != 0:
                at = f"{path}.prescribed_displacement.{tag}.{c}"
                _refuse(f"{at}: {TYPE} takes supports only: every prescribed displacement is zero; the motion is "
                        "control_displacement", at)
    held = {tag: set(components) for tag, components in (p.get("prescribed_displacement") or {}).items()}
    held.update({tag: set(COMPONENTS) for tag, kind in (p.get("supports") or {}).items() if kind == "fixed"})
    for key in _PATTERNS:
        c2._pattern(p, path, key, held)
    steps, where = p["control_displacement"], f"{path}.control_displacement"
    if not 1 <= len(steps) <= MAXIMUM_STEPS:
        _refuse(f"{where}: give 1 to {MAXIMUM_STEPS} displacements ({len(steps)} given)", where, "E-DOMAIN")
    if not all(np.isfinite(float(v)) for v in steps):
        _refuse(f"{where}: every displacement is finite", where, "E-DOMAIN")
    front = p.get("front")
    if front is not None and not 1 <= int(front.get("strip_count", DEFAULT_STRIPS)) <= MAXIMUM_STRIPS:
        _refuse(f"{path}.front.strip_count: 1 to {MAXIMUM_STRIPS}", f"{path}.front.strip_count", "E-DOMAIN")
    if not 1 <= int(p.get("iteration_limit", DEFAULTS["iteration_limit"])) <= MAXIMUM_ITERATIONS:
        _refuse(f"{path}.iteration_limit: 1 to {MAXIMUM_ITERATIONS}", f"{path}.iteration_limit", "E-DOMAIN")
    if not float(p.get("relative_tolerance", DEFAULTS["relative_tolerance"])) > 0:
        _refuse(f"{path}.relative_tolerance: must be above 0", f"{path}.relative_tolerance", "E-DOMAIN")


# ----------------------------------------------------------------------------- the checks on the mesh

def _tagged_by_name(doc, mesh, built, names):
    """``(mesh whose face tags are the sets of names on each face, {name: its tags})``.

    A mesh tag holds a face once, and two names of the document may share faces (an arm's end and the domain side it
    lies on), so the faces under the same names make one tag: the JSON list of the names, ``[]`` for no name. A
    document may use any text as a name, so nothing is read back from a tag's text."""
    from galerkin.mesh3d import Mesh3D
    exterior = np.asarray(mesh.outward_boundary_faces())
    keys = np.sort(exterior, axis=1).tolist()
    under = {tuple(k): [] for k in keys}
    for name, where in names.items():
        faces = np.asarray(thermal3d_natural.selection_faces(doc, mesh, built, name))
        if not len(faces):
            _refuse(f"{where}: {name!r} selects no mesh face", where, "E-SELECTION-UNKNOWN")
        for face in np.sort(faces, axis=1).tolist():
            if tuple(face) not in under:
                _refuse(f"{where}: {name!r} selects a face inside the body; a boundary is an outer face", where)
            under[tuple(face)].append(name)
    label = [tuple(under[tuple(k)]) for k in keys]
    tag_of = {group: json.dumps(group, ensure_ascii=False) for group in dict.fromkeys(label)}
    tags = {tag: exterior[[i for i, x in enumerate(label) if x == group]] for group, tag in tag_of.items()}
    tagged = Mesh3D(np.array(mesh.nodes, dtype=float), np.array(mesh.tets, dtype=int), regions=mesh.regions,
                    region_names=mesh.region_names, tagged_faces=tags)
    return tagged, {name: [tag for group, tag in tag_of.items() if name in group] for name in names}


def _areas(nodes, faces):
    q = np.asarray(nodes)[np.asarray(faces)[:, :3]]
    return np.linalg.norm(np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), axis=1) / 2


def _damage_of_the_cracks(doc, mesh, faces):
    """(E,) 1.0 on the interface faces of the region pairs in ``initial_cracks``, 0.0 elsewhere."""
    _name, p, path = _entry(doc)
    owner = {}
    for t, tet in enumerate(np.asarray(mesh.tets).tolist()):
        for left_out in range(4):
            owner.setdefault(tuple(sorted(tet[:left_out] + tet[left_out + 1:])), t)
    sides = [[mesh.region_names[mesh.regions[owner[tuple(sorted(f))]]] for f in np.asarray(side).tolist()]
             for side in faces]
    damage = np.zeros(len(faces[0]))
    for i, crack in enumerate(p.get("initial_cracks") or []):
        on = np.array([(a, b) == tuple(crack[key] for key in _CRACK_KEYS) for a, b in zip(*sides)])
        if not on.any():
            _refuse(f"{path}.initial_cracks[{i}]: {crack['lower_region']!r} and {crack['upper_region']!r} share no "
                    "surface; a crack lies where the two regions touch", f"{path}.initial_cracks[{i}]")
        damage[on] = 1.0
    if damage.all():
        _refuse(f"{path}.initial_cracks: the cracks cover the whole interface; nothing is left to delaminate",
                f"{path}.initial_cracks", "E-DOMAIN")
    return damage


class Strips:
    """The strips of ``front``: which share of each interface triangle lies in which strip.

    strip_edges (n + 1,): positions along the width axis; shares (E, n): the part of a triangle's area in each strip,
    by exact clipping, so the lengths of a strip that is wholly separated add up to its true length."""

    def __init__(self, nodes, faces, growth_axis, count, path):
        q = np.asarray(nodes)[np.asarray(faces)[:, :3]]
        normal = np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0])
        size = np.linalg.norm(normal, axis=1, keepdims=True)
        across = [c for c in range(3) if np.max(np.abs(np.abs(normal[:, c:c + 1]) - size) / size) <= 1e-9]
        flat = across and np.ptp(q[:, :, across[0]]) <= 1e-9 * np.ptp(q.reshape(-1, 3), axis=0).max()
        if not flat:
            _refuse(f"{path}: the strips need a plane interface parallel to a coordinate plane; leave front out",
                    path)
        grow = COMPONENTS.index(growth_axis)
        if grow == across[0]:
            _refuse(f"{path}.growth_axis: the interface is normal to {growth_axis}; the crack grows along one of the "
                    "other two axes", f"{path}.growth_axis")
        self.growth_axis, self.width_axis = growth_axis, COMPONENTS[3 - grow - across[0]]
        w = q[:, :, 3 - grow - across[0]]
        self.edges = np.linspace(w.min(), w.max(), count + 1)
        below = np.stack([self._below(np.sort(w, axis=1), t) for t in self.edges], axis=1)
        below[:, 0], below[:, -1] = 0.0, 1.0
        self.shares = np.diff(below, axis=1)
        self.area = _areas(nodes, faces)

    @staticmethod
    def _below(w, t):
        """The area fraction of triangles with sorted corner positions w (E, 3) at positions below t."""
        a, b, c = w.T
        with np.errstate(divide="ignore", invalid="ignore"):
            rising = (t - a) ** 2 / ((b - a) * (c - a))
            falling = 1.0 - (c - t) ** 2 / ((c - a) * (c - b))
        return np.where(t <= a, 0.0, np.where(t >= c, 1.0, np.where(t < b, rising, falling)))

    def length(self, fraction):
        """(..., n) m: the area of the given fraction (..., E) of each triangle in a strip, over the strip's width."""
        return (np.asarray(fraction) * self.area) @ self.shares / np.diff(self.edges)


def solver_arguments(doc, plain, route, built) -> tuple:
    """``(ten-node mesh with the interface nodes twice, keyword arguments of solve_cohesive_zone_3d, strips or
    None)`` after every check that needs the mesh."""
    from galerkin.cohesive_zone3d import split_mesh_at_interface
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    _name, p, path = _entry(doc)
    names = {}
    for key in ("supports", "prescribed_displacement", *_PATTERNS):
        for name in p.get(key) or {}:
            names.setdefault(name, f"{path}.{key}.{name}")
    fixed, _by_key, axes = m3.displacement_inputs(doc, plain, built)
    m3.check_rigid_motions(doc, plain, fixed, route)
    held = {(name, c) for name, comps in axes.items() for c in comps}
    for key in _PATTERNS:                                     # a roller's component is known only on the mesh
        for name, weights in p[key].items():
            for c, w in weights.items():
                if float(w) != 0 and (name, COMPONENTS.index(c)) in held:
                    at = f"{path}.{key}.{name}.{c}"
                    _refuse(f"{at}: a weight on a component that a support of {name!r} holds", at)
    tagged, tags = _tagged_by_name(doc, plain, built, names)
    try:
        split, pair = split_mesh_at_interface(tagged, **{side: list(p["interface"][side]) for side in _SIDES},
                                              lower_tag=_TAGS[0], upper_tag=_TAGS[1])
    except ValueError as exc:
        _refuse(f"{path}.interface: {exc}", f"{path}.interface")
    mesh = QuadraticMesh3D.from_mesh(split)
    unknowns = 3 * mesh.num_nodes
    if unknowns > MAXIMUM_UNKNOWNS:
        _refuse(f"mesh.element_size: {unknowns:,} displacement unknowns on ten-node tetrahedra; {TYPE} solves at most "
                f"{MAXIMUM_UNKNOWNS:,}, which already takes tens of minutes. Use a larger mesh.element_size, refine only "
                "the regions at the crack front with mesh.controls, or model half of a symmetric body",
                "mesh.element_size", "E-MESH-COUNT")
    faces = [split.tagged_faces[t] for t in pair]
    damage = _damage_of_the_cracks(doc, split, faces)
    front = p.get("front")
    strips = None if front is None else Strips(split.nodes, faces[0], front["growth_axis"],
                                               int(front.get("strip_count", DEFAULT_STRIPS)), f"{path}.front")
    table = t3._region_materials(doc, plain)
    materials = doc.si["materials"]
    area = {tag: float(_areas(split.nodes, f).sum()) for tag, f in split.tagged_faces.items()}

    def pattern(key):
        out = {}
        for name, weights in p[key].items():
            total = sum(area[t] for t in tags[name])
            for c, w in weights.items():
                for t in tags[name]:                          # the name's weight, by area over the tags it covers
                    at = (t, COMPONENTS.index(c))
                    out[at] = out.get(at, 0.0) + float(w) * (area[t] / total)
        return out

    kwargs = {key: {r: float(materials[m][key]) for r, m in table.items()} for key in MATERIAL_KEYS}
    kwargs.update(cohesive_interface=pair, cohesive_law=cohesive_law(p, path),
                  prescribed_displacement={(t, c): 0.0 for name, comps in axes.items() for t in tags[name]
                                           for c in comps},
                  load_pattern=pattern("load_pattern"), control_pattern=pattern("control_pattern"),
                  control_displacement=[float(v) for v in p["control_displacement"]], initial_damage=damage,
                  relative_tolerance=float(p.get("relative_tolerance", DEFAULTS["relative_tolerance"])),
                  iteration_limit=int(p.get("iteration_limit", DEFAULTS["iteration_limit"])))
    return mesh, kwargs, strips


# ----------------------------------------------------------------------------- the run

def _engine_solve(mesh, kwargs, on_step=None) -> tuple:
    """``(result, the engine's RuntimeWarning texts, None or its CohesiveConvergenceError)``; a path that stopped
    gives the result of its converged steps. The warnings go to the log and the summary, and are given on."""
    from galerkin.cohesive_zone3d import CohesiveConvergenceError, solve_cohesive_zone_3d
    stopped = None
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", RuntimeWarning)
        try:
            solution = solve_cohesive_zone_3d(mesh, **kwargs, on_step=on_step)
        except CohesiveConvergenceError as exc:
            solution, stopped = exc.partial, exc
    for w in caught:
        warnings.warn(w.message, w.category, stacklevel=3)
    return solution, [str(w.message) for w in caught if issubclass(w.category, RuntimeWarning)], stopped


def run_cohesive3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    plain, route, built = nl._build(doc)
    return _solve(doc, plain, route, built, time.perf_counter() - t0, verbose)


def solve_cohesive3d(doc, mesh, verbose=True, on_step=None):
    """Solve a ``mechanics.cohesive3d`` document on an existing mesh (``build_thermal3d_mesh``'s result or its
    ``mesh3d_from_arrays`` read-back); the result is ``simcase.run``'s, bit for bit, with no mesh time.

    ``on_step(done, count)`` is called after each converged step with the number of converged steps and of all steps.
    What it raises ends the solve and reaches the caller unchanged; no result is kept then."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_cohesive3d", TYPE)
    return _solve(doc, mesh, route, built, 0.0, verbose, on_step)


def _solve(doc, plain, route, built, mesh_seconds, verbose, on_step=None):
    _name, _p, path = _entry(doc)
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, plain, route, built))
    t0 = time.perf_counter()
    mesh, kwargs, strips = solver_arguments(doc, plain, route, built)
    mesh_seconds += time.perf_counter() - t0
    t0 = time.perf_counter()
    where, stopped = f"{path}.control_displacement", None
    raised = []

    def report(done, count):
        try:
            on_step(done, count)
        except BaseException as error:                        # the caller's own, not a refusal of the engine
            raised.append(error)
            raise
    try:
        solution, notes, exc = _engine_solve(mesh, kwargs, None if on_step is None else report)
    except ValueError as error:
        if raised:
            raise
        raise DocumentError(f"{path}: {error}", path=path, code="E-CONTRACT") from error
    if raised:                                                # a CohesiveConvergenceError from on_step
        raise raised[0]
    if exc is not None:
        if solution is None:
            _refuse(f"{where}: the path stopped before its first step ({exc}); nothing converged, so nothing is kept. "
                    f"{c2.stop_advice(exc)}", where, "E-PATH-STOPPED")
        k, steps = int(exc.step_index), kwargs["control_displacement"]
        stopped = (steps[k - 1], steps[k], str(exc), c2.stop_advice(exc))
    result = Cohesive3DRunResult(doc, mesh, solution, kwargs, strips, t3._region_materials(doc, plain), route,
                                 {"mesh": mesh_seconds, "solve": time.perf_counter() - t0}, stopped and stopped[:3], notes)
    # softening_zone_element_count is infinite while nothing softens
    if not all(np.isfinite(a).all() for k, a in result.arrays().items() if k != "softening_zone_element_count"):
        _refuse(f"{path}: the solution is not finite; check the constants and the patterns", path, "E-DOMAIN")
    printed = [doc.summary(), *result.result_lines()]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    if stopped is not None:
        error = nl.PathStoppedError(
            f"{where}: the path stopped at {stopped[0]:.12g} m on its way to {stopped[1]:.12g} m ({stopped[2]}); the "
            f"converged part is kept with this error (error.partial; simcase run saves it). {stopped[3]}", path=where,
            code="E-PATH-STOPPED")
        error.partial = result
        raise error
    return result


class Cohesive3DRunResult:
    """The result of a ``mechanics.cohesive3d`` run: ``mesh`` is the ten-node mesh with the interface nodes twice
    (metres), ``solution`` galerkin's ``CohesiveZone3DResult`` (of the converged steps when the path stopped),
    ``strips`` the strips of ``front`` or None."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT
    save = m3._SolidResult.save
    unbounded_arrays = ("softening_zone_element_count",)               # infinite while nothing softens

    def __init__(self, doc, mesh, solution, solver_arguments_, strips, region_materials, route, timings, stopped=None,
                 warnings_=()):
        self.doc, self.mesh, self.solution, self.solver_arguments = doc, mesh, solution, solver_arguments_
        self.strips, self.region_materials, self.route = strips, region_materials, route
        self.timings, self.stopped = timings, stopped
        self.warnings = list(warnings_)
        self.log = []

    @property
    def complete(self) -> bool:
        return self.stopped is None

    @property
    def initial_damage(self):
        return self.solver_arguments["initial_damage"]

    @property
    def relative_energy_imbalance(self):
        """(S,) (external work - strain energy - dissipated energy) / external work after each step (0 with no work)."""
        s = self.solution
        work = s.external_work
        return np.divide(work - s.strain_energy - s.dissipated_energy, work, out=np.zeros(len(work)), where=work != 0)

    @property
    def delaminated_length(self):
        """(S, n) m: in each strip, the interface area with damage 1 over the strip's width, the crack included."""
        return self.strips.length(np.mean(self.solution.damage >= 1.0, axis=2))

    def _faces(self):
        return [np.asarray(self.mesh.tagged_faces[t], dtype=np.int64)
                for t in self.solver_arguments["cohesive_interface"]]

    def _grown(self):
        """(S, E): the fraction of each interface triangle that has separated since the start.

        Taken before any sum over triangles, so that an increase is exactly zero while nothing has grown: the difference
        of two sums is not, their rounding depends on the order of the additions."""
        return np.mean((self.solution.damage >= 1.0) & (self.initial_damage[:, None] < 1.0), axis=2)

    def arrays(self) -> dict:
        lower, upper = self._faces()
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
               "tetrahedron_regions": np.asarray(self.mesh.linear_mesh.regions, dtype=np.int64),
               "interface_lower_faces": lower, "interface_upper_faces": upper,
               "initial_damage": np.asarray(self.initial_damage, dtype=float)}
        out.update({k: np.asarray(getattr(self.solution, k), dtype=np.int64 if k in _INTEGER else float)
                    for k in FIELDS if k not in _OWN})
        if self.strips is not None:
            damage = self.solution.damage
            out.update(strip_edges=self.strips.edges, delaminated_length=self.delaminated_length,
                       delaminated_length_increase=self.strips.length(self._grown()),
                       process_zone_length=self.strips.length(np.mean((damage > 0) & (damage < 1), axis=2)))
        return out

    def _longest_edge(self):
        q = np.asarray(self.mesh.nodes)[self._faces()[0][:, :3]]
        return float(np.linalg.norm(q - np.roll(q, 1, axis=1), axis=2).max())

    def result_lines(self) -> list:
        s = self.solution
        k = int(np.argmax(np.abs(s.force)))
        lower = self._faces()[0]
        crack = float(_areas(self.mesh.nodes, lower)[self.initial_damage == 1].sum())
        out = [f"mesh: {self.mesh.num_nodes} nodes, {self.mesh.num_tets} ten-node tetrahedra; {len(lower)} interface "
               f"triangles, longest edge {self._longest_edge():.6g} m; initial crack {crack:.9g} m^2",
               f"{len(s.force)} step(s); largest force {s.force[k]:.9g} N at control displacement "
               f"{s.control_displacement[k]:.6g} m; delaminated area {s.delaminated_area[-1]:.6g} m^2 at the end"]
        if self.strips is not None:
            growth = self.arrays()["delaminated_length_increase"][-1]
            out.append(f"growth along {self.strips.growth_axis} at the end, strip means across {self.strips.width_axis}: "
                       f"{', '.join(f'{v:.4g}' for v in growth)} m")
        balance = self.relative_energy_imbalance
        worst = int(np.argmax(np.abs(balance)))
        out.append(f"energy balance: {100 * balance[-1]:.3g} % of the external work left at the end, at most "
                   f"{100 * balance[worst]:.3g} % (step {worst})")
        out += [f"warning: {text}" for text in self.warnings]
        if not self.complete:
            out.append(f"stopped at control displacement {self.stopped[0]:.12g} m (target {self.stopped[1]:.12g} m): "
                       f"{self.stopped[2]}")
        return out

    def summary(self) -> dict:
        vo, ta = results_common.value_object, results_common.tagged_array
        doc, s = self.doc, self.solution
        name, p, _path = _entry(doc)
        arrays = self.arrays()
        maps = results_common.field_maps({k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1],
                                              "shape": list(a.shape), "components": FIELDS[k][2]}
                                          for k, a in arrays.items()})
        del maps["field_time_axes"]
        linear = self.mesh.linear_mesh
        volume, regions, lower = linear.volumes(), np.asarray(linear.regions), self._faces()[0]
        area = _areas(self.mesh.nodes, lower)
        cracked = float(area[self.initial_damage == 1].sum())
        law = self.solver_arguments["cohesive_law"]
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **maps,
               "mesh_route": self.route,
               "region_names": list(linear.region_names),
               "regions": {r: {"material": self.region_materials[r], "tetrahedra": int(np.sum(regions == i)),
                               "volume": vo(float(volume[regions == i].sum()), "volume")}
                           for i, r in enumerate(linear.region_names)},
               "materials": results_common.material_summary(doc.si["materials"]),
               "mesh": {"nodes": self.mesh.num_nodes, "tetrahedra": self.mesh.num_tets,
                        "interface_faces": len(lower), "boundary_tags": sorted({name for key in ("supports", "prescribed_displacement", *_PATTERNS)
                                                  for name in p.get(key) or {}})},
               "study": {"type": "single"},
               "interface": {**{side: list(p["interface"][side]) for side in _SIDES},
                             **{k: vo(getattr(law, k), k) for k in LAW_KEYS},
                             "mixed_mode_exponent": law.mixed_mode_exponent,
                             "area": vo(float(area.sum()), "area"),
                             "initial_crack_area": vo(cracked, "area"),
                             "longest_edge": vo(self._longest_edge(), "length")},
               "initial_cracks": [dict(crack) for crack in p.get("initial_cracks") or []],
               "supports": dict(p.get("supports") or {}),
               "prescribed_displacement": {t: {k: vo(float(x), "prescribed_displacement") for k, x in comps.items()}
                                           for t, comps in (p.get("prescribed_displacement") or {}).items()},
               **{key: {t: dict(c) for t, c in p[key].items()} for key in _PATTERNS},
               "relative_tolerance": self.solver_arguments["relative_tolerance"],
               "iteration_limit": self.solver_arguments["iteration_limit"],
               "complete": self.complete}
        if not self.complete:
            reached, target, reason = self.stopped
            out["stopped"] = {"at_control_displacement": vo(reached, "control_displacement"),
                              "target": vo(target, "control_displacement"), "reason": reason}
        out["peak_step"] = int(np.argmax(np.abs(s.force)))
        for key in ("control_displacement", "force", "load_point_displacement", "delaminated_area",
                    "process_zone_area", "dissipated_energy", "external_work", "strain_energy"):
            out[key] = ta(arrays[key], key)
        out["delaminated_area_increase"] = ta(self._grown() @ area, "delaminated_area_increase")
        if self.strips is not None:
            growth = arrays["delaminated_length_increase"]
            out["front"] = {"growth_axis": self.strips.growth_axis, "width_axis": self.strips.width_axis,
                            "strip_count": len(self.strips.edges) - 1,
                            "value": "mean over the strip of the length with damage 1; the process zone ahead of it is "
                                     "not in it",
                            "strip_edges": ta(self.strips.edges, "strip_edges"),
                            "delaminated_length": ta(arrays["delaminated_length"][-1], "delaminated_length"),
                            "delaminated_length_increase": ta(growth[-1], "delaminated_length_increase"),
                            "process_zone_length": ta(arrays["process_zone_length"][-1], "process_zone_length"),
                            "front_spread": ta(np.ptp(arrays["delaminated_length"], axis=1), "front_spread")}
        out["relative_energy_imbalance"] = [float(v) for v in self.relative_energy_imbalance]
        out["warnings"] = list(self.warnings)
        out["softening_zone_element_count"] = [float(v) if np.isfinite(v) else None      # inf: nothing softens
                                               for v in arrays["softening_zone_element_count"]]
        for key in _INTEGER:
            out[key] = [int(v) for v in arrays[key]]
        results_common.dumps_summary(out)
        return out


def summary_cohesive3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p, path = _entry(doc)
    i, steps, front = p["interface"], p["control_displacement"], p.get("front")
    law = ", ".join(f"{k} {_authored(doc, f'{path}.interface.{k}')}" for k in LAW_KEYS)
    held = {**(p.get("supports") or {}), **{t: "".join(c) for t, c in (p.get("prescribed_displacement") or {}).items()}}
    lines = [
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: 3D cohesive-zone delamination (bilinear mixed-mode law; ten-node tetrahedra)",
        f"  component {doc.component.name}: element_size {_authored(doc, 'mesh.element_size')}; interface "
        f"{'+'.join(i['lower_regions'])} | {'+'.join(i['upper_regions'])}, {len(p.get('initial_cracks') or [])} "
        "initial crack(s)",
        f"  law: {law}",
        f"  supports {held}; load {p['load_pattern']}; control {p['control_pattern']}",
        f"  {len(steps)} step(s) of control displacement, {float(min(steps)):.6g} m to {float(max(steps)):.6g} m"]
    if front is not None:
        lines.append(f"  front: growth along {front['growth_axis']}, {int(front.get('strip_count', DEFAULT_STRIPS))} "
                     "strips across the width")
    return "\n".join([*lines, f"  result: {RESULT_FORMAT}"])


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({TYPE}), precedence=84,
    validate=validate_cohesive3d, run=run_cohesive3d, summary=summary_cohesive3d,
    result_types=(Cohesive3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for mechanics.cohesive3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
