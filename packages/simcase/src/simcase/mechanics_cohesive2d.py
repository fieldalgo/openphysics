# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.cohesive2d``: delamination of the interface between two regions of a ``2d`` component (format 0.3).

The kind connects a document to ``galerkin.cohesive_zone2d.solve_cohesive_zone_2d`` on P1 triangles, per metre of
depth: linear elastic regions, a bilinear mixed-mode cohesive law on every mesh edge two named regions share, and a
sequence of controlled displacements.

- ``interface``: ``lower_region``, ``upper_region`` and the law's six constants;
- ``initial_cracks``: straight segments along the interface whose damage starts at 1. Both ends must be mesh nodes of
  the interface: a crack that would end between two nodes is refused, not moved (draw a vertex there);
- ``prescribed_displacement``: supports, by component, zero only;
- ``load_pattern`` f and ``control_pattern`` c: ``{boundary: {"x": weight, "y": weight}}``. Each step solves
  equilibrium under the forces P f with the weighted mean displacement c . u equal to the step's entry of
  ``control_displacement``; P is a result.

A path that stops keeps its converged steps (``E-PATH-STOPPED``, ``error.partial``).
See docs/packages/simcase/mechanics_cohesive2d.md.
"""

from __future__ import annotations

import time
import warnings

import numpy as np

from physmat.kernels import told_apart

from . import em_axisymmetric as common
from . import mechanics3d as m3
from . import results_common
from .diagnostics import DocumentError
from .mechanics import CLAMPS, COMPONENTS, PLANES, displacement_components_03, single_study_03
from .registry import PhysicsKind, register

TYPE = "mechanics.cohesive2d"
KIND_NAME = "cohesive2d"
RESULT_FORMAT = "mechanics.cohesive2d-result-v1"
FIELD_LAYOUT = "cohesive2d-p1-regions-v1"
MATERIAL_KEYS = ("youngs_modulus", "poisson_ratio")
LAW_KEYS = ("cohesive_stiffness", "cohesive_normal_strength", "cohesive_shear_strength", "mode_i_fracture_energy",
            "mode_ii_fracture_energy")
DEFAULTS = {"relative_tolerance": 1e-8, "iteration_limit": 30}
DEFAULT_EXPONENT = 2.0
MAXIMUM_STEPS = 500
#: A last force below this part of the largest leaves stresses of an unloaded body, which say nothing of the triangles.
LEAST_FORCE = 1e-2
#: The stiffness ratio of the arms below which they are told (``_stiff_cells.note``), set on 72 random documents: of the 42 whose force was more than
#: 5 % of its peak off, or whose crack grew more than 10 % off, one had a larger ratio, and 3 of the 30 others a smaller one. Here the bending of the
#: arms is the load itself, so the stricter limit for a bending hidden in other loads is not needed.
LEAST_STIFFNESS = 0.93
MAXIMUM_CRACKS = 20
MAXIMUM_TRIANGLES = 100_000
MAXIMUM_ITERATIONS = 1000
#: a crack end is on an interface node within this fraction of the shortest interface edge
NODE_TOLERANCE = 1e-6
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y"]),
    "triangles": (None, "triangle_connectivity", None),
    "triangle_regions": (None, "triangles", None),
    "interface_lower_edges": (None, "interface_edge_connectivity", None),
    "interface_upper_edges": (None, "interface_edge_connectivity", None),
    "initial_damage": ("initial_damage", "interface_edges", None),
    "control_displacement": ("control_displacement", "steps", None),
    "force_per_depth": ("force_per_depth", "steps", None),
    "load_point_displacement": ("load_point_displacement", "steps", None),
    "damage": ("damage", "steps_interface_edge_ends", None),
    "mean_damage": ("mean_damage", "steps_interface_edges", None),
    "delaminated_length": ("delaminated_length", "steps", None),
    "process_zone_length": ("process_zone_length", "steps", None),
    "dissipated_energy_per_depth": ("dissipated_energy_per_depth", "steps", None),
    "external_work_per_depth": ("external_work_per_depth", "steps", None),
    "strain_energy_per_depth": ("strain_energy_per_depth", "steps", None),
    "iteration_count": ("iteration_count", "steps", None),
    "substep_count": ("substep_count", "steps", None),
    "dissipation_control_substep_count": ("dissipation_control_substep_count", "steps", None),
    "displacement": ("displacement", "nodes", ["x", "y"]),
    "interface_separation": ("interface_separation", "interface_edge_ends", ["sliding", "opening"]),
    "interface_traction": ("interface_traction", "interface_edge_ends", ["sliding", "opening"]),
}
_INTEGER = ("iteration_count", "substep_count", "dissipation_control_substep_count")
_OWN = ("node_coordinates", "triangles", "triangle_regions", "interface_lower_edges", "interface_upper_edges",
        "initial_damage")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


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
           {"pattern": f"{p}.plane", "kind": "enum", "values": list(PLANES), "required": True},
           obj("interface", required=True),
           {"pattern": f"{p}.interface.lower_region", "kind": "string", "required": True},
           {"pattern": f"{p}.interface.upper_region", "kind": "string", "required": True},
           *[q(f"interface.{key}", required=True) for key in LAW_KEYS],
           q("interface.mixed_mode_exponent", forms=("BD", "AV"), default=DEFAULT_EXPONENT,
             default_reason=f"the engine's default {DEFAULT_EXPONENT}"),
           obj("initial_cracks", "LIST"), obj("initial_cracks[]"),
           q("initial_cracks[].from", "position", ("SL",), required=True),
           q("initial_cracks[].to", "position", ("SL",), required=True),
           obj("prescribed_displacement", required=True),
           q("prescribed_displacement.*", "prescribed_displacement", ("CO",), components=list(COMPONENTS))]
    for key in ("load_pattern", "control_pattern"):
        out += [obj(key, required=True), obj(f"{key}.*"),
                *[q(f"{key}.*.{c}", "load_pattern_weight", ("BD", "AV")) for c in COMPONENTS]]
    out += [q("control_displacement", forms=("SL", "TA"), required=True),
            q("relative_tolerance", forms=("BD", "AV"), default=DEFAULTS["relative_tolerance"],
              default_reason=f"the engine's default {DEFAULTS['relative_tolerance']}"),
            q("iteration_limit", forms=("BC",), default=DEFAULTS["iteration_limit"],
              default_reason=f"the engine's default {DEFAULTS['iteration_limit']}"),
            refused("supports", f"{TYPE} takes its supports as prescribed_displacement with zero values (such as "
                    "{\"right\": {\"x\": \"0 mm\", \"y\": \"0 mm\"}}); supports is a 3D key"),
            refused("initial_damage", f"{TYPE} starts intact except along initial_cracks"),
            refused("load_factors", f"{TYPE} steps a controlled displacement; give control_displacement"),
            refused("load_path", f"{TYPE} steps a controlled displacement; give control_displacement"),
            refused("traction", f"{TYPE} applies its load through load_pattern; the force per depth is a result"),
            refused("gauge_pressure", f"{TYPE} applies its load through load_pattern; the force per depth is a result"),
            refused("body_force_density", f"{TYPE} takes no body force"),
            refused("force", f"{TYPE} takes no given force; the force per depth is a result (load_pattern, "
                    "control_displacement)"),
            refused("force_per_depth", f"{TYPE} takes no given force; the force per depth is a result (load_pattern, "
                    "control_displacement)"),
            refused("element_order", f"{TYPE} solves on linear (P1) triangles only")]
    out += [refused(key, f"{TYPE} is isothermal; it takes no heat") for key in (
        "stress_free_temperature", "prescribed_temperature", "inward_heat_flux", "convection",
        "heat_source_density")]
    out += [refused(key, f"{TYPE} takes it from materials.<m>") for key in MATERIAL_KEYS]
    out += [refused(key, f"{TYPE} takes {key} in interface") for key in (*LAW_KEYS, "mixed_mode_exponent")]
    reason = "structural default of mechanics documents"
    out += [{"pattern": "materials.*", "kind": "override", "library": "none", "reads": {TYPE: list(MATERIAL_KEYS)}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": reason},
            {"pattern": "results.save_fields", "kind": "override", "default": True, "default_reason": reason},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": reason + " (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one displacement path"}]
    return tuple(out)


def _refuse_03(tree):
    """A document of this kind has a version 1 block with one ``2d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 2d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes a 2d component")
    return None


# ----------------------------------------------------------------------------- validation

def cohesive_law(p, path):
    """galerkin's ``CohesiveLaw2D`` of the entry; a law that would not soften is refused at its toughness."""
    from galerkin.cohesive_zone2d import CohesiveLaw2D
    i = p["interface"]
    values = {key: float(i[key]) for key in LAW_KEYS}
    for key, value in values.items():
        if not (np.isfinite(value) and value > 0):
            _refuse(f"{path}.interface.{key}: must be above 0", f"{path}.interface.{key}", "E-DOMAIN")
    eta = float(i.get("mixed_mode_exponent", DEFAULT_EXPONENT))
    if not (np.isfinite(eta) and eta >= 1):
        _refuse(f"{path}.interface.mixed_mode_exponent: must be at least 1", f"{path}.interface.mixed_mode_exponent",
                "E-DOMAIN")
    for strength, energy in (("cohesive_normal_strength", "mode_i_fracture_energy"),
                             ("cohesive_shear_strength", "mode_ii_fracture_energy")):
        final, onset = 2 * values[energy] / values[strength], values[strength] / values["cohesive_stiffness"]
        if not final > onset:
            told = told_apart(final, onset)
            _refuse(f"{path}.interface.{energy}: the final separation 2 {energy} / {strength} = {told[0]} m must "
                    f"exceed the onset separation {strength} / cohesive_stiffness = {told[1]} m; raise {energy} or "
                    "cohesive_stiffness", f"{path}.interface.{energy}", "E-DOMAIN")
    return CohesiveLaw2D(**values, mixed_mode_exponent=eta)


def _pattern(p, path, key, held):
    weights = [float(w) for components in p[key].values() for w in components.values()]
    if not any(weights):
        _refuse(f"{path}.{key}: give at least one nonzero weight, such as {{\"upper_end\": {{\"y\": 1}}}}",
                f"{path}.{key}", "E-KEY-MISSING")
    for tag, components in p[key].items():
        for c, w in components.items():
            at = f"{path}.{key}.{tag}.{c}"
            if not np.isfinite(float(w)):
                _refuse(f"{at}: expected a finite weight", at, "E-DOMAIN")
            if float(w) != 0 and c in held.get(tag, {}):
                _refuse(f"{at}: a weight on a component that prescribed_displacement.{tag} holds", at)


def validate_cohesive2d(doc) -> None:
    from .mechanics_regions import _boundary_names
    from .thermal_regions import (SIDES, boundary_names, handoff_03, mesh_controls_03, region_geometry_03,
                                  region_materials_table_03, region_mesh_settings_03)
    if doc.si is None:
        _refuse(f"{TYPE} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    _name, p, path = common.entry(doc)
    region_mesh_settings_03(doc, TYPE)
    h = handoff_03(doc)
    names = region_geometry_03(doc, h, "mechanics") | {"background"}
    mesh_controls_03(doc, h)
    for mname in region_materials_table_03(doc, h, MATERIAL_KEYS, TYPE, "mechanical properties"):
        spec = doc.si["materials"][mname]
        if not float(spec["youngs_modulus"]) > 0:
            _refuse("youngs_modulus: expected a positive modulus", f"materials.{mname}.youngs_modulus", "E-DOMAIN")
        if not -1 < float(spec["poisson_ratio"]) < 0.5:
            _refuse("poisson_ratio: must lie in (-1, 0.5)", f"materials.{mname}.poisson_ratio", "E-DOMAIN")
    pair = [p["interface"][key] for key in ("lower_region", "upper_region")]
    for key, region in zip(("lower_region", "upper_region"), pair):
        if region not in names:
            _refuse(f"{path}.interface.{key}: no region {region!r}; expected one of {sorted(names)}",
                    f"{path}.interface.{key}", "E-SELECTION-UNKNOWN")
    if pair[0] == pair[1]:
        _refuse(f"{path}.interface.upper_region: the interface lies between two different regions",
                f"{path}.interface.upper_region")
    cohesive_law(p, path)
    tags, outside, inside = boundary_names(h)
    allowed = set(SIDES) | tags | outside
    for key in ("prescribed_displacement", "load_pattern", "control_pattern"):
        _boundary_names(p[key], allowed, inside, f"{path}.{key}")
    displacement_components_03(p, path)
    held = p["prescribed_displacement"]
    for tag, components in held.items():
        for c, value in components.items():
            if float(value) != 0:
                at = f"{path}.prescribed_displacement.{tag}.{c}"
                _refuse(f"{at}: {TYPE} takes supports only: every prescribed displacement is zero; the motion is "
                        "control_displacement", at)
    for key in ("load_pattern", "control_pattern"):
        _pattern(p, path, key, held)
    steps = p["control_displacement"]
    if not 1 <= len(steps) <= MAXIMUM_STEPS:
        _refuse(f"{path}.control_displacement: give 1 to {MAXIMUM_STEPS} displacements ({len(steps)} given)",
                f"{path}.control_displacement", "E-DOMAIN")
    if not all(np.isfinite(float(v)) for v in steps):
        _refuse(f"{path}.control_displacement: every displacement is finite", f"{path}.control_displacement",
                "E-DOMAIN")
    cracks = p.get("initial_cracks") or []
    if len(cracks) > MAXIMUM_CRACKS:
        _refuse(f"{path}.initial_cracks: at most {MAXIMUM_CRACKS} segments ({len(cracks)} given)",
                f"{path}.initial_cracks", "E-DOMAIN")
    for i, crack in enumerate(cracks):
        at = f"{path}.initial_cracks[{i}]"
        for key in ("from", "to"):
            if len(crack[key]) != 2:
                _refuse(f"{at}.{key}: give the position [x, y]", f"{at}.{key}", "E-VALUE-FORM")
        if [float(v) for v in crack["from"]] == [float(v) for v in crack["to"]]:
            _refuse(f"{at}: from and to are the same point; a crack has a length", at, "E-DOMAIN")
    limit = int(p.get("iteration_limit", DEFAULTS["iteration_limit"]))
    if not 1 <= limit <= MAXIMUM_ITERATIONS:
        _refuse(f"{path}.iteration_limit: 1 to {MAXIMUM_ITERATIONS}", f"{path}.iteration_limit", "E-DOMAIN")
    if not float(p.get("relative_tolerance", DEFAULTS["relative_tolerance"])) > 0:
        _refuse(f"{path}.relative_tolerance: must be above 0", f"{path}.relative_tolerance", "E-DOMAIN")
    single_study_03(doc, TYPE)


# ----------------------------------------------------------------------------- the interface

def interface_mesh(doc, mesh):
    """``(mesh with the interface nodes duplicated, CohesiveInterface2D)`` of the document's region mesh."""
    from galerkin.cohesive_zone2d import split_mesh_at_interface
    _name, p, path = common.entry(doc)
    i = p["interface"]
    for key in ("lower_region", "upper_region"):
        if i[key] not in mesh.region_names:
            _refuse(f"{path}.interface.{key}: region {i[key]!r} has no mesh triangle (later features cover it)",
                    f"{path}.interface.{key}")
    try:
        return split_mesh_at_interface(mesh, lower_region=i["lower_region"], upper_region=i["upper_region"])
    except ValueError as exc:
        _refuse(f"{path}.interface: {exc}", f"{path}.interface")


def initial_damage(doc, mesh, interface) -> np.ndarray:
    """(E,) 1.0 on every interface edge an initial crack covers, 0.0 elsewhere."""
    _name, p, path = common.entry(doc)
    nodes = np.asarray(mesh.nodes, dtype=float)
    edges = np.asarray(interface.lower_edges)
    a, b = nodes[edges[:, 0]], nodes[edges[:, 1]]
    lengths = np.linalg.norm(b - a, axis=1)
    tol = NODE_TOLERANCE * float(lengths.min())
    on_interface = nodes[np.unique(edges)]
    damage = np.zeros(len(edges))
    for k, crack in enumerate(p.get("initial_cracks") or []):
        at = f"{path}.initial_cracks[{k}]"
        ends = {key: np.array([float(v) for v in crack[key]]) for key in ("from", "to")}
        for key, point in ends.items():
            distance = np.linalg.norm(on_interface - point, axis=1)
            near = int(np.argmin(distance))
            if distance[near] > tol:
                x, y = on_interface[near]
                _refuse(f"{at}.{key}: ({point[0]:.9g} m, {point[1]:.9g} m) is not a mesh node of the interface; the "
                        f"nearest is ({x:.9g} m, {y:.9g} m), {distance[near]:.3g} m away. A crack ends at a node: draw "
                        "one there, for example by giving a region at the interface as a polygon with a vertex at the "
                        "crack tip, or move the end", f"{at}.{key}", "E-DOMAIN")
        start, span = ends["from"], ends["to"] - ends["from"]
        length = float(np.linalg.norm(span))
        unit = span / length

        def inside(q):
            s = (q - start) @ unit
            off = np.linalg.norm(q - start - s[:, None] * unit, axis=1)
            return (off <= tol) & (s >= -tol) & (s <= length + tol)
        covered = inside(a) & inside(b)
        if abs(float(lengths[covered].sum()) - length) > tol * max(1, int(covered.sum())):
            _refuse(f"{at}: only {float(lengths[covered].sum()):.9g} m of the {length:.9g} m segment lies on the "
                    "interface; a crack follows the interface edges", at, "E-DOMAIN")
        damage[covered] = 1.0
    if damage.all():
        _refuse(f"{path}.initial_cracks: the cracks cover the whole interface; nothing is left to delaminate",
                f"{path}.initial_cracks", "E-DOMAIN")
    return damage


def solver_arguments(doc, plain, region_materials) -> tuple:
    """``(split mesh, keyword arguments of solve_cohesive_zone_2d)`` after every check that needs the mesh."""
    from .mechanics_regions import rigid_free_regions
    _name, p, path = common.entry(doc)
    if len(plain.triangles) > MAXIMUM_TRIANGLES:
        _refuse(f"mesh.element_size: {len(plain.triangles):,} triangles; {TYPE} solves at most {MAXIMUM_TRIANGLES:,}. "
                "Use a larger mesh.element_size, or refine only the interface with mesh.controls", "mesh.element_size",
                "E-MESH-COUNT")
    for key in ("prescribed_displacement", "load_pattern", "control_pattern"):
        for tag in p[key]:
            if not len(np.asarray(plain.boundary_edges.get(tag, ()))):
                _refuse(f"{path}.{key}.{tag}: no mesh edge lies on {tag!r}", f"{path}.{key}.{tag}",
                        "E-SELECTION-UNKNOWN")
    at = {c: i for i, c in enumerate(COMPONENTS)}
    held = {(int(n), at[c]): 0.0 for tag, components in p["prescribed_displacement"].items() for c in components
            for n in np.unique(plain.boundary_edges[tag])}
    free = rigid_free_regions(plain, held)
    if free:
        _refuse(f"{path}.prescribed_displacement: constraints leave a rigid-body motion free in the part of the body "
                f"made of regions {free[0]}; fix x and y and block rotation{CLAMPS}", f"{path}.prescribed_displacement")
    mesh, interface = interface_mesh(doc, plain)
    damage = initial_damage(doc, mesh, interface)
    materials = doc.si["materials"]
    kwargs = {key: {r: float(materials[m][key]) for r, m in region_materials.items()} for key in MATERIAL_KEYS}
    kwargs.update(plane=p["plane"], interface=interface, cohesive_law=cohesive_law(p, path),
                  prescribed_displacement={(tag, at[c]): 0.0 for tag, components in p["prescribed_displacement"].items()
                                           for c in components},
                  control_displacement=[float(v) for v in p["control_displacement"]], initial_damage=damage,
                  relative_tolerance=float(p.get("relative_tolerance", DEFAULTS["relative_tolerance"])),
                  iteration_limit=int(p.get("iteration_limit", DEFAULTS["iteration_limit"])))
    for key in ("load_pattern", "control_pattern"):
        kwargs[key] = {(tag, at[c]): float(w) for tag, components in p[key].items() for c, w in components.items()}
    return mesh, kwargs


# ----------------------------------------------------------------------------- the run

def stop_advice(exc) -> str:
    """What to change when the engine stopped the path; the 3D documents say the same."""
    if exc.separated:
        return "End the path before the parts separate, or give the loose part a support"
    return "Refine the interface or give smaller steps, or end the path before the interface comes apart"


def _engine_solve(engine, mesh, kwargs) -> tuple:
    """``(result, the engine's RuntimeWarning texts)``. The engine warns when a step breaks the work balance; the texts
    go to the log and the summary, and the warnings are given on."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", RuntimeWarning)
        solution = engine.solve_cohesive_zone_2d(mesh, **kwargs)
    for w in caught:
        warnings.warn(w.message, w.category, stacklevel=3)
    return solution, [str(w.message) for w in caught if issubclass(w.category, RuntimeWarning)]


def _note_stiff_cells(result):
    """``W-P1-LOCKING`` when the linear triangles of the arms are too stiff for their bending at the last step, whose displacement the
    engine gives. The arms then store too little energy per force: the crack starts too late and the force comes out too large."""
    from types import SimpleNamespace

    from galerkin.kernels import element_constitutive

    from . import _stiff_cells
    s, mesh, given = result.solution, result.mesh, result.solver_arguments
    force = np.abs(s.force_per_depth)
    if not force[-1] > LEAST_FORCE * force.max():
        return
    nodes, cells = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles)
    corners = nodes[cells]
    inverse = np.linalg.inv(np.stack([corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]], axis=2))
    gradient = np.concatenate([-inverse.sum(axis=1, keepdims=True), inverse], axis=1)
    slope = np.einsum("tad,tai->tid", gradient, np.asarray(s.displacement, dtype=float).reshape(-1, 2)[cells])
    strain = np.stack([slope[:, 0, 0], slope[:, 1, 1], slope[:, 0, 1] + slope[:, 1, 0]], axis=1)
    inputs = {key: given[key] for key in MATERIAL_KEYS}
    law = element_constitutive(mesh, *inputs.values(), plane=given["plane"])
    solved = SimpleNamespace(stress=np.einsum("tij,tj->ti", law, strain), displacement=np.asarray(s.displacement).reshape(-1, 2))
    _stiff_cells.note(result.doc, mesh, solved, inputs, "mesh.element_size", None, plane=given["plane"],
                      loaded=LEAST_STIFFNESS)


def run_cohesive2d(doc, verbose=True):
    from galerkin import cohesive_zone2d as engine
    from .mechanics_nonlinear3d import PathStoppedError
    doc.validate()
    doc = doc.copy()
    doc.validate()
    _name, _p, path = common.entry(doc)
    plain, region_materials, mesh_seconds = common.mesh(doc)
    t0 = time.perf_counter()
    mesh, kwargs = solver_arguments(doc, plain, region_materials)
    where, stopped = f"{path}.control_displacement", None
    try:
        solution, notes = _engine_solve(engine, mesh, kwargs)
    except engine.CohesiveConvergenceError as exc:
        k, steps = int(exc.step_index), kwargs["control_displacement"]
        if k == 0:
            _refuse(f"{where}: the path stopped before its first step ({exc}); nothing converged, so nothing is kept. "
                    f"{stop_advice(exc)}", where, "E-PATH-STOPPED")
        # the converged steps again: the same arithmetic, so the same arrays
        solution, notes = _engine_solve(engine, mesh, dict(kwargs, control_displacement=steps[:k]))
        stopped, advice = (steps[k - 1], steps[k], str(exc)), stop_advice(exc)
    except ValueError as exc:
        raise DocumentError(f"{path}: {exc}", path=path, code="E-CONTRACT") from exc
    result = Cohesive2DRunResult(doc, mesh, solution, kwargs, region_materials,
                                 {"mesh": mesh_seconds, "solve": time.perf_counter() - t0}, stopped, notes)
    if not all(np.isfinite(a).all() for a in result.arrays().values()):
        _refuse(f"{path}: the solution is not finite; check the constants and the patterns", path, "E-DOMAIN")
    _note_stiff_cells(result)
    printed = [doc.summary(), *result.result_lines()]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    if stopped is not None:
        error = PathStoppedError(f"{where}: the path stopped at {stopped[0]:.12g} m on its way to {stopped[1]:.12g} m "
                                 f"({stopped[2]}); the converged part is kept with this error (error.partial; simcase "
                                 f"run saves it). {advice}", path=where,
                                 code="E-PATH-STOPPED")
        error.partial = result
        raise error
    return result


class Cohesive2DRunResult:
    """The result of a ``mechanics.cohesive2d`` run, per metre of depth: ``mesh`` has the interface nodes twice
    (metres), ``solution`` is galerkin's ``CohesiveZone2DResult`` (of the converged steps when the path stopped)."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT
    save = m3._SolidResult.save

    def __init__(self, doc, mesh, solution, solver_arguments_, region_materials, timings, stopped=None,
                 warnings_=()):
        self.doc, self.mesh, self.solution, self.solver_arguments = doc, mesh, solution, solver_arguments_
        self.region_materials, self.timings, self.stopped = region_materials, timings, stopped
        self.warnings = list(warnings_)
        self.log = []

    @property
    def complete(self) -> bool:
        return self.stopped is None

    @property
    def interface(self):
        return self.solver_arguments["interface"]

    @property
    def initial_damage(self):
        return self.solver_arguments["initial_damage"]

    @property
    def relative_energy_imbalance(self):
        """(S,) (external work - strain energy - dissipated energy) / external work after each step (0 with no work)."""
        s = self.solution
        left = s.external_work_per_depth - s.strain_energy_per_depth - s.dissipated_energy_per_depth
        work = s.external_work_per_depth
        return np.divide(left, work, out=np.zeros(len(work)), where=work != 0)

    def _edge_lengths(self):
        nodes, edges = np.asarray(self.mesh.nodes), np.asarray(self.interface.lower_edges)
        return np.linalg.norm(nodes[edges[:, 1]] - nodes[edges[:, 0]], axis=1)

    @property
    def delaminated_length_increase(self) -> float:
        """m: the fully damaged interface length at the last step beyond the initial cracks."""
        return float(self.solution.delaminated_length[-1] - self._edge_lengths()[self.initial_damage == 1].sum())

    def arrays(self) -> dict:
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "interface_lower_edges": np.asarray(self.interface.lower_edges, dtype=np.int64),
               "interface_upper_edges": np.asarray(self.interface.upper_edges, dtype=np.int64),
               "initial_damage": np.asarray(self.initial_damage, dtype=float)}
        out.update({k: np.asarray(getattr(self.solution, k), dtype=np.int64 if k in _INTEGER else float)
                    for k in FIELDS if k not in _OWN})
        return out

    def result_lines(self) -> list:
        s = self.solution
        k = int(np.argmax(np.abs(s.force_per_depth)))
        out = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles; {len(self._edge_lengths())} "
               f"interface edges, longest {self._edge_lengths().max():.6g} m; initial crack "
               f"{float(self._edge_lengths()[self.initial_damage == 1].sum()):.9g} m",
               f"{len(s.force_per_depth)} step(s); largest force {s.force_per_depth[k]:.9g} N/m at control "
               f"displacement {s.control_displacement[k]:.6g} m; delaminated length "
               f"{s.delaminated_length[-1]:.6g} m at the end, {self.delaminated_length_increase:.6g} m more than drawn"]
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
        from .thermal_regions import depth_03
        vo, ta = results_common.value_object, results_common.tagged_array
        doc, s = self.doc, self.solution
        name, p, _path = common.entry(doc)
        arrays = self.arrays()
        maps = results_common.field_maps({k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1],
                                              "shape": list(a.shape), "components": FIELDS[k][2]}
                                          for k, a in arrays.items()})
        del maps["field_time_axes"]
        areas, regions, lengths = self.mesh.areas(), np.asarray(self.mesh.regions), self._edge_lengths()
        law = self.solver_arguments["cohesive_law"]
        peak = int(np.argmax(np.abs(s.force_per_depth)))
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **maps,
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r], "triangles": int(np.sum(regions == i)),
                               "area": vo(float(areas[regions == i].sum()), "area")}
                           for i, r in enumerate(self.mesh.region_names)},
               "materials": results_common.material_summary(doc.si["materials"]),
               "mesh": {"nodes": len(self.mesh.nodes), "triangles": len(self.mesh.triangles),
                        "interface_edges": len(lengths), "boundary_tags": sorted(self.mesh.boundary_edges)},
               "study": {"type": "single"},
               "plane": p["plane"],
               "interface": {"lower_region": p["interface"]["lower_region"],
                             "upper_region": p["interface"]["upper_region"],
                             **{k: vo(getattr(law, k), k) for k in LAW_KEYS},
                             "mixed_mode_exponent": law.mixed_mode_exponent,
                             "length": vo(float(lengths.sum()), "length"),
                             "initial_crack_length": vo(float(lengths[self.initial_damage == 1].sum()), "length"),
                             "longest_edge": vo(float(lengths.max()), "length")},
               "prescribed_displacement": {t: {k: vo(x, "prescribed_displacement") for k, x in comps.items()}
                                           for t, comps in p["prescribed_displacement"].items()},
               "load_pattern": {t: dict(c) for t, c in p["load_pattern"].items()},
               "control_pattern": {t: dict(c) for t, c in p["control_pattern"].items()},
               "relative_tolerance": self.solver_arguments["relative_tolerance"],
               "iteration_limit": self.solver_arguments["iteration_limit"],
               "complete": self.complete}
        if not self.complete:
            reached, target, reason = self.stopped
            out["stopped"] = {"at_control_displacement": vo(reached, "control_displacement"),
                              "target": vo(target, "control_displacement"), "reason": reason}
        out["peak_step"] = peak
        for key in ("control_displacement", "force_per_depth", "load_point_displacement", "delaminated_length",
                    "process_zone_length", "dissipated_energy_per_depth", "external_work_per_depth",
                    "strain_energy_per_depth"):
            out[key] = ta(arrays[key], key)
        out["delaminated_length_increase"] = vo(self.delaminated_length_increase, "length")
        out["relative_energy_imbalance"] = [float(v) for v in self.relative_energy_imbalance]
        out["warnings"] = list(self.warnings)
        for key in _INTEGER:
            out[key] = [int(v) for v in arrays[key]]
        results_common.add_depth_totals(out, depth_03(doc))
        results_common.dumps_summary(out)
        return out


def summary_cohesive2d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p, path = common.entry(doc)
    i, steps = p["interface"], p["control_displacement"]
    law = ", ".join(f"{k} {_authored(doc, f'{path}.interface.{k}')}" for k in LAW_KEYS)
    held = {t: "".join(c) for t, c in p["prescribed_displacement"].items()}
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: cohesive-zone delamination, plane {p['plane']} (bilinear mixed-mode law; P1)",
        f"  component {doc.component.name}: element_size {_authored(doc, 'mesh.element_size')}; interface "
        f"{i['lower_region']} | {i['upper_region']}, {len(p.get('initial_cracks') or [])} initial crack(s)",
        f"  law: {law}",
        f"  supports {held}; load {p['load_pattern']}; control {p['control_pattern']}",
        f"  {len(steps)} step(s) of control displacement, {float(min(steps)):.6g} m to {float(max(steps)):.6g} m",
        f"  result: {RESULT_FORMAT}"])


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({TYPE}), precedence=79,
    validate=validate_cohesive2d, run=run_cohesive2d, summary=summary_cohesive2d,
    result_types=(Cohesive2DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for mechanics.cohesive2d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
