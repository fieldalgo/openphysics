# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.topology3d``: minimum-compliance topology optimization of a ``3d`` component (format 0.3).

The kind connects a document to ``galerkin.topology_optimization3d.optimize_compliance_3d`` on P1 tetrahedra:
density-based topology optimization with the SIMP stiffness law, a density filter of fixed physical radius and the
optimality-criteria update. Every meshed region is the design domain of one solid material (``youngs_modulus``,
``poisson_ratio``); the loads and supports are those of ``mechanics.elasticity3d``:

- ``supports``: ``{boundary: "fixed"}``, zero displacement (the engine takes supports, not imposed motion; a roller
  is not taken);
- ``traction``: ``{boundary: [x, y, z]}`` in Pa, the total traction, and ``body_force_density``: ``[x, y, z]`` in
  N/m^3 (constant, not scaled by the density);
- ``volume_fraction`` in (0, 1): the volume-weighted mean of the filtered density every design keeps;
- ``filter_radius`` (a length > 0), ``penalization_exponent`` (>= 1, default 3), ``minimum_stiffness_ratio``
  (default 1e-9), ``move_limit`` (default 0.2), ``relative_tolerance`` (default 1e-2), ``iteration_limit`` (0 to
  1000, default 200).

The result holds the final design (``design_density``, ``filtered_density``: one value per tetrahedron), the
displacement of the final design and the history (``compliance`` and ``volume_fraction`` at the start and after
every update, ``relative_update`` per update). The run stops when the largest design change of an update is at most
``relative_tolerance`` or after ``iteration_limit`` updates; ``reason`` says which. Judge convergence on the
compliance history as well: the engine's optimality-criteria update can keep changing gray densities while the
compliance has settled.
"""

from __future__ import annotations

import copy
import math
import time

import numpy as np

from physmat.kernels import told_apart

from . import mesh3d_locking, mechanics3d as m3
from . import thermal3d as t3
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

TYPE = "mechanics.topology3d"
KIND_NAME = "topology3d"
RESULT_FORMAT = "mechanics.topology3d-result-v1"
FIELD_LAYOUT = "topology3d-p1-tet-regions-v1"
MATERIAL_KEYS = ("youngs_modulus", "poisson_ratio")
#: the engine's defaults, written into the summary when absent
DEFAULTS = {"penalization_exponent": 3.0, "minimum_stiffness_ratio": 1e-9, "move_limit": 0.2,
            "relative_tolerance": 1e-2, "iteration_limit": 200}
MAXIMUM_ITERATIONS = 1000
#: W-FILTER-RADIUS below this mean number of neighbouring tetrahedra: the filter is then all but absent. Chosen after
#: measuring, not by the rule registered for 2D: halving the element moved the compliance by 19 to 45 % at every radius.
LEAST_NEIGHBOURS = 1
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "design_density": ("design_density", "tetrahedra", None),
    "filtered_density": ("filtered_density", "tetrahedra", None),
    "displacement": ("displacement", "nodes", ["x", "y", "z"]),
    "compliance": ("compliance", "iterations", None),
    "volume_fraction": ("volume_fraction", "iterations", None),
    "relative_update": ("relative_update", "updates", None),
}
_BOUNDARY_KEYS = (("supports", "A support"), ("traction", "A load"))


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

#: the end of ``W-P1-LOCKING`` before the optimization; ``flag_design`` looks at the thin members that it makes
STARTING_SHAPE = "This is said of the starting shape; the final design is judged by its own strains"


def _slots():
    p = "physics.*{" + TYPE + "}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    def default(key, quantity, forms, value):
        return q(key, quantity, forms, default=value, default_reason=f"the engine's default {value}")

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           {"pattern": f"{p}.supports", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": f"{p}.supports.*", "kind": "enum", "values": ["fixed"],
            "refused_values": {"roller": f"{TYPE} takes fixed supports only (the engine holds every component of a "
                                         "support at zero)"}},
           {"pattern": f"{p}.traction", "kind": "structural", "forms": ["OBJECT"]},
           q("traction.*", "traction", ("SL", "TA")),
           q("body_force_density", "body_force_density", ("SL", "TA"), default=None,
             default_reason="absent: no body force (no value is assumed)"),
           q("volume_fraction", "volume_fraction", ("BD", "AV"), required=True),
           q("filter_radius", "filter_radius", required=True),
           default("penalization_exponent", "penalization_exponent", ("BD", "AV"), DEFAULTS["penalization_exponent"]),
           default("minimum_stiffness_ratio", "minimum_stiffness_ratio", ("BD", "AV"),
                   DEFAULTS["minimum_stiffness_ratio"]),
           default("move_limit", "move_limit", ("BD", "AV"), DEFAULTS["move_limit"]),
           default("relative_tolerance", "relative_tolerance", ("BD", "AV"), DEFAULTS["relative_tolerance"]),
           default("iteration_limit", "iteration_limit", ("BC",), DEFAULTS["iteration_limit"]),
           refused("gauge_pressure", f"{TYPE} takes a traction ([x, y, z] in Pa); a gauge pressure is not taken"),
           refused("prescribed_displacement", f"{TYPE} takes supports: {{boundary: \"fixed\"}}; the engine holds "
                   "supports at zero, not imposed motion"),
           refused("gravitational_acceleration", f"{TYPE} takes a constant body_force_density; self-weight that "
                   "scales with the density is not taken"),
           refused("force", "point loads are not supported; give a traction on a boundary"),
           refused("element_order", f"{TYPE} optimizes on four-node (P1) tetrahedra only"),
           refused("plane", f"{TYPE} optimizes a 3d body; plane is a 2D key")]
    out += [refused(key, f"{TYPE} takes it from materials.<m>") for key in MATERIAL_KEYS]
    out += [{"pattern": "materials.*", "kind": "override", "library": "none", "reads": {TYPE: list(MATERIAL_KEYS)}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of mechanics documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one optimization"}]
    return tuple(out)


def _refuse_03(tree):
    """A topology document has a version 1 block with one ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes a 3d component")
    return None


# ----------------------------------------------------------------------------- validation

def parameters(p) -> dict:
    """The optimization parameters of the entry, with the engine's defaults for those it leaves out."""
    out = {"volume_fraction": float(p["volume_fraction"]), "filter_radius": float(p["filter_radius"])}
    for key, value in DEFAULTS.items():
        out[key] = float(p[key]) if key in p else value
    out["iteration_limit"] = int(out["iteration_limit"])
    return out


#: ``summary.json``'s sentence on the optimality residual, for a reader who does not know the term
OPTIMALITY_RESIDUAL_MEANING = (
    "How far the final design is from an optimum: 0 where no small shift of material lowers the compliance any further, "
    "and larger the more such a shift still would.")


def check_step(v, path) -> None:
    """Refuse a move limit at or below the tolerance: the first update would already stop as converged."""
    move, tolerance = v["move_limit"], v["relative_tolerance"]
    if move <= tolerance:
        where = f"{path}.move_limit"
        told = told_apart(move, tolerance)
        _refuse(f"{where}: move_limit {told[0]} must be above relative_tolerance {told[1]}: no update can change a "
                "density by more than move_limit, so the run would stop as converged after one update, whatever the "
                f"design. Raise move_limit (default {DEFAULTS['move_limit']:g}) or give a relative_tolerance below "
                f"{told[0]}", where, "E-DOMAIN")


def validate_topology3d(doc) -> None:
    if doc.si is None:
        _refuse(f"{TYPE} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {TYPE} (for example "0.1 m")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {TYPE} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc)
    comp = doc.component
    m3.check_materials(doc, plan, MATERIAL_KEYS, TYPE)
    used = sorted({m for m in plan.regions.values() if m is not None})
    if len(used) != 1:
        _refuse(f"materials: {TYPE} optimizes one solid material over every region; the regions name "
                f"{', '.join(used)}", "materials")
    if not p.get("supports"):
        _refuse(f"{path}.supports: give at least one support, such as {{\"x0\": \"fixed\"}}", f"{path}.supports",
                "E-KEY-MISSING")
    for key, need in _BOUNDARY_KEYS:
        for boundary in p.get(key) or {}:
            m3._check_name(plan, comp, boundary, f"{path}.{key}.{boundary}", need)
    for boundary, vector in (p.get("traction") or {}).items():
        m3._vector3(vector, f"{path}.traction.{boundary}", "traction")
    if p.get("body_force_density") is not None:
        m3._vector3(p["body_force_density"], f"{path}.body_force_density", "body_force_density")
    if not p.get("traction") and p.get("body_force_density") is None:
        _refuse(f"{path}: give a load: a traction on a boundary or a body_force_density", path, "E-KEY-MISSING")
    v = parameters(p)
    checks = (("volume_fraction", 0 < v["volume_fraction"] < 1, "between 0 and 1 (both excluded)"),
              ("filter_radius", v["filter_radius"] > 0 and math.isfinite(v["filter_radius"]), "a length above 0"),
              ("penalization_exponent", v["penalization_exponent"] >= 1 and math.isfinite(v["penalization_exponent"]),
               "at least 1"),
              ("minimum_stiffness_ratio", 0 < v["minimum_stiffness_ratio"] < 1, "between 0 and 1 (both excluded)"),
              ("move_limit", 0 < v["move_limit"] <= 1, "above 0 and at most 1"),
              ("relative_tolerance", v["relative_tolerance"] > 0 and math.isfinite(v["relative_tolerance"]),
               "above 0"),
              ("iteration_limit", 0 <= v["iteration_limit"] <= MAXIMUM_ITERATIONS, f"0 to {MAXIMUM_ITERATIONS}"))
    for key, ok, words in checks:
        if not ok:
            _refuse(f"{path}.{key}: {key.replace('_', ' ')} is {words}", f"{path}.{key}", "E-DOMAIN")
    check_step(v, path)
    m3.support_notes(doc, plan, comp, [k for key in ("supports", "traction") for k in p.get(key) or {}], path)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {TYPE} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; plots=true is not supported", "results.plots")


# ----------------------------------------------------------------------------- solver inputs and run

def mean_neighbours(nodes, elements, radius) -> float:
    """How many other elements have their centroid within ``radius`` of an element's, on average."""
    from scipy.spatial import cKDTree
    tree = cKDTree(np.asarray(nodes, dtype=float)[np.asarray(elements)].mean(axis=1))
    return tree.count_neighbors(tree, radius) / len(elements) - 1.0


def flag_filter_radius(doc, path, neighbours, least, what) -> None:
    """``W-FILTER-RADIUS`` when the density filter averages over fewer than ``least`` other elements (``what``)."""
    from physmat.units import Diagnostic
    if neighbours < least:
        doc.diagnostics.append(Diagnostic(
            "W-FILTER-RADIUS", f"{path}.filter_radius",
            f"on average {neighbours:.2g} other {what} lie within filter_radius, so the filter does little or nothing and "
            "the design depends on the mesh; give at least two element sizes"))


def flag_iteration_limit(doc, path, result, limit, tolerance) -> None:
    """``W-ITERATION-LIMIT`` when the updates ended at ``limit`` instead of converging. A limit of 0 asks for the start
    design alone and is not warned about."""
    from physmat.units import Diagnostic
    if result.reason == "iteration_limit" and limit > 0:
        last = float(np.asarray(result.relative_update)[-1])
        doc.diagnostics.append(Diagnostic(
            "W-ITERATION-LIMIT", f"{path}.iteration_limit",
            f"the optimization stopped at its limit of {limit} update(s) and has not converged: the last update still "
            f"changed the design by {last:.2g}, and relative_tolerance is {tolerance:.2g}. The design and its "
            "compliance are not those of an optimum; give a larger iteration_limit"))


#: W-P1-LOCKING below this estimated ratio of the computed to the true compliance (``galerkin.stress_recovery.design_stiffness``):
#: the true error is about twice the estimated one. Of 300 random designs 57 were more than 10 % off, all below this; none of 167
#: within 5 % was
LEAST_DESIGN_STIFFNESS = 0.9625
#: W-DESIGN-UNIFORM when no filtered density is farther than this from the volume fraction
UNIFORM_DESIGN = 0.2


def flag_design(doc, path, mesh, opt, kwargs, start=()) -> None:
    """``W-P1-LOCKING`` when the linear elements are too stiff for the final design, ``W-DESIGN-UNIFORM`` when it is still the
    uniform one that the run starts from. Neither changes the result. ``start``: the ``W-P1-LOCKING`` of the starting shape, which goes
    into that of the design, so that a document has one."""
    from galerkin.stress_recovery import design_stiffness

    from . import _small_strain
    density, least = np.asarray(opt.filtered_density, dtype=float), kwargs["minimum_stiffness_ratio"]
    scale = least + np.clip(density, 0, 1)**kwargs["penalization_exponent"]*(1 - least)
    ratio = design_stiffness(mesh, displacement=opt.displacement, youngs_modulus=kwargs["youngs_modulus"]*scale, poisson_ratio=kwargs["poisson_ratio"],
                             plane=kwargs.get("plane"))
    if ratio < LEAST_DESIGN_STIFFNESS:
        few, most = 100*(1 - ratio), 100*(1 - ratio**2)                                     # the estimate sees half of a small error
        shape = "".join(f". The starting shape is coarse too: {d.message.removesuffix('. ' + STARTING_SHAPE)}" for d in start)
        _small_strain.add(doc, "W-P1-LOCKING", "mesh.element_size", (
            f"the strain jumps between neighbouring linear elements are large: they are too stiff for the final design, which bends in "
            f"members a few elements wide. Its compliance is about {few:.0f} to {most:.0f} % too small. Use a smaller element size at the same "
            f"filter_radius{shape}"))
    else:
        doc.diagnostics.extend(start)
    volume, tolerance = kwargs["volume_fraction"], kwargs["relative_tolerance"]
    far = float(np.abs(density - volume).max())
    if opt.iteration_count and kwargs["penalization_exponent"] > 1 and volume < 1 and far < UNIFORM_DESIGN:
        if opt.reason == "converged":
            smaller = 1e-3 if tolerance > 1e-3 else tolerance/10
            check = f"run it again with relative_tolerance {smaller:.2g} (this run: {tolerance:.2g}) and an iteration_limit of 400 or more"
        else:
            check = f"run it again with a larger iteration_limit (this run: {kwargs['iteration_limit']})"
        _small_strain.add(doc, "W-DESIGN-UNIFORM", f"{path}.relative_tolerance", (
            f"the final design is still almost the uniform one of the start: every density is within {far:.2g} of the volume fraction "
            f"{volume:.3g} after {int(opt.iteration_count)} updates ({opt.reason}). A load that strains the part almost evenly makes the first "
            "changes small, so the run can stop before a layout forms; it is also possible that no layout is much stiffer than this one. To "
            f"find out, {check}, and compare the compliances"))


def solver_inputs(doc, mesh, built, route=None):
    """``(the mesh the load tags are on, the keyword arguments of optimize_compliance_3d)``, after the size, support
    and load checks of ``mechanics.elasticity3d``."""
    name, p = next(iter(doc.si["physics"].items()))
    m3.check_size(mesh)
    fixed, by_key, axes = m3.support_inputs(doc, mesh, built)
    m3.check_rigid_motions(doc, mesh, fixed, route)
    traction, load_mesh = m3._load_inputs(doc, mesh, built, axes)
    material = doc.si["materials"][next(m for m in t3._region_materials(doc, mesh).values())]
    body = p.get("body_force_density")
    kwargs = {"youngs_modulus": float(material["youngs_modulus"]), "poisson_ratio": float(material["poisson_ratio"]),
              "prescribed_displacement": {pair: 0.0 for pair in sorted(fixed)},
              "body_force_density": None if body is None else tuple(float(v) for v in body),
              "traction": {tag: tuple(v) for tag, v in traction.items()} or None}
    v = parameters(p)
    kwargs.update(volume_fraction=v["volume_fraction"], filter_radius=v["filter_radius"],
                  penalization_exponent=v["penalization_exponent"], minimum_stiffness_ratio=v["minimum_stiffness_ratio"],
                  move_limit=v["move_limit"], relative_tolerance=v["relative_tolerance"],
                  iteration_limit=v["iteration_limit"])
    return load_mesh, kwargs, by_key, axes


def run_topology3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def _accepted(document, mesh, name):
    from .schema import Document
    doc = document if isinstance(document, Document) else Document.from_dict(copy.deepcopy(document))
    doc.validate()
    if doc.sole_physics()[1].get("type") != TYPE:
        raise DocumentError(f"{name} takes a {TYPE} document", path="physics", code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    mesh, route, built = t3._accept(doc, mesh)
    return doc, mesh, route, built


def solve_topology3d(doc, mesh, verbose=True):
    """Optimize a ``mechanics.topology3d`` document on an existing mesh (``build_thermal3d_mesh``'s result for the
    document, or its ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit, with no mesh time."""
    doc, mesh, route, built = _accepted(doc, mesh, "solve_topology3d")
    return _solve(doc, mesh, route, built, 0.0, verbose)


def check_topology3d(document, mesh) -> None:
    """Refuse a ``mechanics.topology3d`` document on a mesh as ``run`` refuses it before the optimization: the size
    bound, the supports (faces, rigid motions) and the loads. Nothing is solved."""
    doc, mesh, route, built = _accepted(document, mesh, "check_topology3d")
    solver_inputs(doc, mesh, built, route)


def topology3d_supports(document, mesh) -> dict:
    """The displacement components each support holds on a mesh, by support key (all three: fixed only)."""
    doc, mesh, _route, built = _accepted(document, mesh, "topology3d_supports")
    _fixed, _by_key, axes = m3.support_inputs(doc, mesh, built)
    return {key: tuple("xyz"[c] for c in comps) for key, comps in axes.items()}


def _solve(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.topology_optimization3d import optimize_compliance_3d
    name, _p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    load_mesh, kwargs, supports, axes = solver_inputs(doc, mesh, built, route)
    flag_filter_radius(doc, path, mean_neighbours(mesh.nodes, mesh.tets, kwargs["filter_radius"]), LEAST_NEIGHBOURS,
                       "tetrahedra")
    start: list = []
    mesh3d_locking.warn(doc, mesh, kwargs["prescribed_displacement"], note=STARTING_SHAPE, into=start)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        opt = optimize_compliance_3d(load_mesh, **kwargs)
    except ValueError as exc:
        doc.diagnostics.extend(start)
        raise DocumentError(f"{path}: {exc}", path=path, code="E-CONTRACT") from exc
    arrays = (opt.design_density, opt.filtered_density, opt.displacement, opt.compliance, opt.volume_fraction)
    if not all(np.isfinite(np.asarray(a)).all() for a in arrays):
        _refuse(f"{path}: the optimization is not finite; check youngs_modulus and the loads", path, "E-DOMAIN")
    flag_design(doc, path, mesh, opt, kwargs, start)
    result = Topology3DRunResult(doc, mesh, opt, route, supports, {"mesh": t_mesh, "solve": time.perf_counter() - t0},
                                 built, axes)
    flag_iteration_limit(doc, path, result, kwargs["iteration_limit"], kwargs["relative_tolerance"])
    c = np.asarray(opt.compliance)
    printed = [doc.summary(), f"{opt.iteration_count} update(s), {opt.reason}; compliance {c[0]:.12g} J at the start, "
               f"{c[-1]:.12g} J at the end; volume fraction {float(np.asarray(opt.volume_fraction)[-1]):.12g}; "
               f"optimality residual {result.optimality_residual:.3g} (0 at an optimum)"]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


class Topology3DRunResult:
    """The result of a ``mechanics.topology3d`` run: the mesh (``galerkin.Mesh3D``, metres; without the load tags),
    the engine's ``TopologyOptimization3DResult`` (``optimization``) and the route."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT
    save = m3._SolidResult.save

    def __init__(self, doc, mesh, optimization, route, supports, timings, built=None, axes=None):
        self.doc, self.mesh, self.optimization, self.route = doc, mesh, optimization, route
        self.supports, self.timings, self.built, self.axes = supports, timings, built, axes
        self.log = []

    @property
    def design_density(self):
        return self.optimization.design_density

    @property
    def filtered_density(self):
        return self.optimization.filtered_density

    @property
    def displacement(self):
        return self.optimization.displacement

    @property
    def compliance(self):
        return self.optimization.compliance

    @property
    def volume_fraction(self):
        return self.optimization.volume_fraction

    @property
    def relative_update(self):
        return self.optimization.relative_update

    @property
    def iteration_count(self) -> int:
        return int(self.optimization.iteration_count)

    @property
    def reason(self) -> str:
        return str(self.optimization.reason)

    @property
    def optimality_residual(self) -> float:
        """The final design's relative first-order optimality residual (1): 0 at an optimum."""
        return float(np.asarray(self.optimization.optimality_residual)[-1])

    @property
    def maximum_displacement(self) -> float:
        """m: the largest |u| of the final design."""
        return float(np.linalg.norm(np.asarray(self.displacement, dtype=float), axis=1).max())

    def arrays(self) -> dict:
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "design_density": np.asarray(self.design_density, dtype=float),
                "filtered_density": np.asarray(self.filtered_density, dtype=float),
                "displacement": np.asarray(self.displacement, dtype=float),
                "compliance": np.asarray(self.compliance, dtype=float),
                "volume_fraction": np.asarray(self.volume_fraction, dtype=float),
                "relative_update": np.asarray(self.relative_update, dtype=float)}

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                      "components": FIELDS[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        c = np.asarray(self.compliance, dtype=float)
        v = parameters(p)
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(doc.si["materials"]),
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"},
                  "supports": dict(p["supports"]),
                  "traction": {t: ta(x, "traction") for t, x in (p.get("traction") or {}).items()},
                  "body_force_density": (None if p.get("body_force_density") is None
                                         else ta(p["body_force_density"], "body_force_density")),
                  "optimization": {"penalization_exponent": v["penalization_exponent"],
                                   "minimum_stiffness_ratio": v["minimum_stiffness_ratio"],
                                   "move_limit": v["move_limit"], "relative_tolerance": v["relative_tolerance"],
                                   "iteration_limit": v["iteration_limit"],
                                   "target_volume_fraction": v["volume_fraction"],
                                   "filter_radius": vo(v["filter_radius"], "filter_radius")},
                  "iteration_count": self.iteration_count,
                  "reason": self.reason,
                  "initial_compliance": vo(float(c[0]), "compliance"),
                  "compliance": vo(float(c[-1]), "compliance"),
                  "final_volume_fraction": float(np.asarray(self.volume_fraction)[-1]),
                  "last_relative_update": (float(np.asarray(self.relative_update)[-1])
                                           if len(np.asarray(self.relative_update)) else None),
                  "optimality_residual": {"value": self.optimality_residual, "meaning": OPTIMALITY_RESIDUAL_MEANING},
                  "maximum_displacement": vo(self.maximum_displacement, "maximum_displacement")}
        results_common.dumps_summary(result)
        return result


def summary_topology3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    v = parameters(p)
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: minimum-compliance topology optimization of a 3d solid (SIMP, density filter, "
           "optimality criteria; P1)",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{_authored(doc, 'mesh.element_size')}",
           f"  volume fraction {v['volume_fraction']:g}, filter radius {_authored(doc, f'physics.{name}.filter_radius')}, "
           f"penalization {v['penalization_exponent']:g}, at most {v['iteration_limit']} update(s)",
           f"  supports {sorted(p['supports'])}; loads {sorted(p.get('traction') or {})}"
           + (" and a body force" if p.get("body_force_density") is not None else ""),
           f"  result: {RESULT_FORMAT}"]
    return "\n".join(out)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({TYPE}), precedence=57,
    validate=validate_topology3d, run=run_topology3d, summary=summary_topology3d,
    result_types=(Topology3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for mechanics.topology3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
