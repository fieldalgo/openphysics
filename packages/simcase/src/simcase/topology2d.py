# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.topology2d``: minimum-compliance topology optimization of a ``2d`` component (format 0.3).

The kind connects a document to ``galerkin.topology_optimization.optimize_compliance`` on P1 triangles, per metre of
depth: the SIMP stiffness law, a density filter of fixed physical radius and the optimality-criteria update. Every
meshed region is the design domain of one solid material; a void feature is a hole the design cannot fill. The
optimization keys, defaults and limits are those of ``mechanics.topology3d``; geometry, boundary names and
``prescribed_displacement`` are those of the 2D region mechanics documents (``simcase.mechanics_regions``), and every
prescribed value must be zero (supports, by component, so a roller is ``{"y": "0 mm"}``).
See docs/packages/simcase/mechanics_topology2d.md.
"""

from __future__ import annotations

import math
import time

import numpy as np

from . import em_axisymmetric as common
from . import mechanics3d as m3
from . import results_common
from .diagnostics import DocumentError
from .mechanics import CLAMPS, COMPONENTS, PLANES, default_traction_free_03, displacement_components_03, single_study_03, \
    vector_03
from .registry import PhysicsKind, register
from .topology3d import (DEFAULTS, MATERIAL_KEYS, MAXIMUM_ITERATIONS, OPTIMALITY_RESIDUAL_MEANING, check_step,
                         flag_design, flag_filter_radius, flag_iteration_limit, mean_neighbours, parameters)

TYPE = "mechanics.topology2d"
KIND_NAME = "topology2d"
RESULT_FORMAT = "mechanics.topology2d-result-v1"
FIELD_LAYOUT = "topology2d-p1-regions-v1"
MAXIMUM_TRIANGLES = 200_000
#: entries of the density filter (``filter_pairs``), about 110 to 120 bytes each while the engine builds it: 2.4 GB
#: at the limit
MAXIMUM_FILTER_ENTRIES = 20_000_000
#: W-FILTER-RADIUS below this mean number of neighbouring triangles within the filter radius. From it on, the final
#: compliance of two plates changed by less than 5 % when the element was halved; at 1.5 and fewer it changed by up to 13 %.
LEAST_NEIGHBOURS = 3
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y"]),
    "triangles": (None, "triangle_connectivity", None),
    "triangle_regions": (None, "triangles", None),
    "design_density": ("design_density", "triangles", None),
    "filtered_density": ("filtered_density", "triangles", None),
    "displacement": ("displacement", "nodes", ["x", "y"]),
    "compliance_per_depth": ("compliance_per_depth", "iterations", None),
    "volume_fraction": ("volume_fraction", "iterations", None),
    "relative_update": ("relative_update", "updates", None),
    "optimality_residual": ("optimality_residual", "iterations", None),
}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def _slots():
    p = "physics.*{" + TYPE + "}"

    def q(key, quantity, forms=("BD", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    def default(key, forms=("BD", "AV")):
        return q(key, key, forms, default=DEFAULTS[key], default_reason=f"the engine's default {DEFAULTS[key]}")

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           {"pattern": f"{p}.plane", "kind": "enum", "values": list(PLANES), "required": True},
           {"pattern": f"{p}.prescribed_displacement", "kind": "structural", "forms": ["OBJECT"], "required": True},
           q("prescribed_displacement.*", "prescribed_displacement", ("CO",), components=list(COMPONENTS)),
           {"pattern": f"{p}.traction", "kind": "structural", "forms": ["OBJECT"]},
           q("traction.*", "traction", ("SL", "TA")),
           q("body_force_density", "body_force_density", ("SL", "TA"), default=None,
             default_reason="absent: no body force (no value is assumed)"),
           q("volume_fraction", "volume_fraction", required=True),
           q("filter_radius", "filter_radius", ("QS", "AV"), required=True),
           default("penalization_exponent"), default("minimum_stiffness_ratio"), default("move_limit"),
           default("relative_tolerance"), default("iteration_limit", ("BC",)),
           refused("supports", f"{TYPE} takes its supports as prescribed_displacement with zero values (such as "
                   "{\"left\": {\"x\": \"0 mm\", \"y\": \"0 mm\"}}); supports is a 3D key"),
           refused("gauge_pressure", f"{TYPE} takes a traction ([x, y] in Pa); a gauge pressure is not taken"),
           refused("gravitational_acceleration", f"{TYPE} takes a constant body_force_density; self-weight that "
                   "scales with the density is not taken"),
           refused("force", "point loads are not supported; give a traction on a boundary"),
           refused("force_per_depth", "point loads are not supported; give a traction on a boundary"),
           refused("element_order", f"{TYPE} optimizes on linear (P1) triangles only")]
    out += [refused(key, f"{TYPE} is isothermal; it takes no heat") for key in (
        "stress_free_temperature", "prescribed_temperature", "inward_heat_flux", "convection",
        "heat_source_density")]
    out += [refused(key, f"{TYPE} takes it from materials.<m>") for key in MATERIAL_KEYS]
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
             "default_reason": "structural default: one optimization"}]
    return tuple(out)


def _refuse_03(tree):
    """A document of this kind has a version 1 block with one ``2d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 2d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes a 2d component (3d takes "
                "mechanics.topology3d)")
    return None


# ----------------------------------------------------------------------------- validation

def validate_topology2d(doc) -> None:
    from .mechanics_regions import _boundary_names
    from .thermal_regions import (SIDES, boundary_names, exterior_sides, handoff_03, mesh_controls_03,
                                  region_geometry_03, region_materials_table_03, region_mesh_settings_03)
    if doc.si is None:
        _refuse(f"{TYPE} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    name, p, path = common.entry(doc)
    region_mesh_settings_03(doc, TYPE)
    h = handoff_03(doc)
    region_geometry_03(doc, h, "mechanics")
    mesh_controls_03(doc, h)
    used = region_materials_table_03(doc, h, MATERIAL_KEYS, TYPE, "mechanical properties")
    if len(used) != 1:
        _refuse(f"materials: {TYPE} optimizes one solid material over every region; the regions name "
                f"{', '.join(sorted(used))}", "materials")
    where, solid = f"materials.{used[0]}", doc.si["materials"][used[0]]
    if not float(solid["youngs_modulus"]) > 0:
        _refuse("youngs_modulus: expected a positive modulus", f"{where}.youngs_modulus", "E-DOMAIN")
    if not -1 < float(solid["poisson_ratio"]) < 0.5:
        _refuse("poisson_ratio: must lie in (-1, 0.5)", f"{where}.poisson_ratio", "E-DOMAIN")
    tags, outside, inside = boundary_names(h)
    allowed = set(SIDES) | tags | outside
    for key in ("prescribed_displacement", "traction"):
        _boundary_names(p.get(key) or {}, allowed, inside, f"{path}.{key}")
    displacement_components_03(p, path)
    held = p["prescribed_displacement"]
    for tag, components in held.items():
        for c, value in components.items():
            if float(value) != 0:
                at = f"{path}.prescribed_displacement.{tag}.{c}"
                _refuse(f"{at}: {TYPE} takes supports only: every prescribed displacement is zero, not an imposed "
                        "motion", at)
    if {c for components in held.values() for c in components} != set(COMPONENTS):
        _refuse(f"{path}.prescribed_displacement: constraints leave a rigid-body motion free; fix x and y somewhere, "
                f"and block rotation{CLAMPS}", f"{path}.prescribed_displacement")
    for tag, vector in (p.get("traction") or {}).items():
        t = vector_03(vector, f"{path}.traction.{tag}", "traction")
        for i, c in enumerate(COMPONENTS):
            if c in held.get(tag, {}) and t[i] != 0:
                _refuse(f"{path}.traction.{tag}: nonzero {c} traction on a boundary whose {c} displacement is "
                        "prescribed", f"{path}.traction.{tag}")
    if p.get("body_force_density") is not None:
        vector_03(p["body_force_density"], f"{path}.body_force_density", "body_force_density")
    if not p.get("traction") and p.get("body_force_density") is None:
        _refuse(f"{path}: give a load: a traction on a boundary or a body_force_density", path, "E-KEY-MISSING")
    v = parameters(p)
    for key, ok, words in (
            ("volume_fraction", 0 < v["volume_fraction"] < 1, "between 0 and 1 (both excluded)"),
            ("filter_radius", v["filter_radius"] > 0 and math.isfinite(v["filter_radius"]), "a length above 0"),
            ("penalization_exponent", v["penalization_exponent"] >= 1 and math.isfinite(v["penalization_exponent"]),
             "at least 1"),
            ("minimum_stiffness_ratio", 0 < v["minimum_stiffness_ratio"] < 1, "between 0 and 1 (both excluded)"),
            ("move_limit", 0 < v["move_limit"] <= 1, "above 0 and at most 1"),
            ("relative_tolerance", v["relative_tolerance"] > 0 and math.isfinite(v["relative_tolerance"]), "above 0"),
            ("iteration_limit", 0 <= v["iteration_limit"] <= MAXIMUM_ITERATIONS, f"0 to {MAXIMUM_ITERATIONS}")):
        if not ok:
            _refuse(f"{path}.{key}: {key.replace('_', ' ')} is {words}", f"{path}.{key}", "E-DOMAIN")
    check_step(v, path)
    default_traction_free_03(doc, name, p, exterior_sides(h)[1])
    single_study_03(doc, TYPE)


# ----------------------------------------------------------------------------- solver inputs and run

def filter_pairs(mesh, radius) -> int:
    """How many entries the engine's density filter gathers: ordered pairs of triangles, each with itself included,
    whose centroids lie within ``radius``. Counted, not estimated: a mesh refined in one place has most of them
    there."""
    from scipy.spatial import cKDTree
    tree = cKDTree(np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.triangles)].mean(axis=1))
    return int(tree.count_neighbors(tree, radius))


def solver_arguments(doc, mesh, region_materials) -> dict:
    """The keyword arguments of ``optimize_compliance`` on the document's mesh, after the size and support checks."""
    from .mechanics_regions import region_mechanics_inputs
    _name, p, path = common.entry(doc)
    v = parameters(p)
    if len(mesh.triangles) > MAXIMUM_TRIANGLES:
        _refuse(f"mesh.element_size: {len(mesh.triangles):,} triangles; {TYPE} optimizes at most "
                f"{MAXIMUM_TRIANGLES:,}. Use a larger mesh.element_size", "mesh.element_size", "E-MESH-COUNT")
    entries = filter_pairs(mesh, v["filter_radius"])
    if entries > MAXIMUM_FILTER_ENTRIES:
        _refuse(f"{path}.filter_radius: the density filter would couple {entries:,} pairs of triangles; the limit is "
                f"{MAXIMUM_FILTER_ENTRIES:,}. Use a smaller filter_radius, or larger triangles where the mesh "
                "is finest",
                f"{path}.filter_radius", "E-DOMAIN")
    inputs = region_mechanics_inputs(doc, mesh, region_materials)
    material = doc.si["materials"][next(iter(set(region_materials.values())))]
    return {"youngs_modulus": float(material["youngs_modulus"]), "poisson_ratio": float(material["poisson_ratio"]),
            "plane": p["plane"], "prescribed_displacement": inputs["prescribed_displacement"],
            "body_force_density": inputs["body_force_density"], "traction": inputs["traction"], **v}


def run_topology2d(doc, verbose=True):
    from galerkin.topology_optimization import optimize_compliance
    doc.validate()
    doc = doc.copy()
    doc.validate()
    _name, _p, path = common.entry(doc)
    mesh, region_materials, mesh_seconds = common.mesh(doc)
    t0 = time.perf_counter()
    kwargs = solver_arguments(doc, mesh, region_materials)
    flag_filter_radius(doc, path, mean_neighbours(mesh.nodes, mesh.triangles, kwargs["filter_radius"]),
                       LEAST_NEIGHBOURS, "triangles")
    try:
        opt = optimize_compliance(mesh, **kwargs)
    except ValueError as exc:
        raise DocumentError(f"{path}: {exc}", path=path, code="E-CONTRACT") from exc
    result = Topology2DRunResult(doc, mesh, opt, region_materials,
                                 {"mesh": mesh_seconds, "solve": time.perf_counter() - t0})
    if not all(np.isfinite(a).all() for a in result.arrays().values()):
        _refuse(f"{path}: the optimization is not finite; check youngs_modulus and the loads", path, "E-DOMAIN")
    flag_iteration_limit(doc, path, result, kwargs["iteration_limit"], kwargs["relative_tolerance"])
    flag_design(doc, path, mesh, opt, kwargs)
    c = result.compliance_per_depth
    printed = [doc.summary(), f"mesh: {len(mesh.nodes)} nodes, {len(mesh.triangles)} triangles",
               f"{result.iteration_count} update(s), {result.reason}; compliance {c[0]:.12g} J/m at the start, "
               f"{c[-1]:.12g} J/m at the end; volume fraction {result.volume_fraction[-1]:.12g}; optimality residual "
               f"{result.optimality_residual[-1]:.3g} (0 at an optimum)"]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


class Topology2DRunResult:
    """The result of a ``mechanics.topology2d`` run, per metre of depth: the mesh (``galerkin.Mesh``, metres) and the
    engine's ``TopologyOptimizationResult`` (``optimization``)."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT
    save = m3._SolidResult.save

    def __init__(self, doc, mesh, optimization, region_materials, timings):
        self.doc, self.mesh, self.optimization = doc, mesh, optimization
        self.region_materials, self.timings = region_materials, timings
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
    def compliance_per_depth(self):
        return np.asarray(self.optimization.compliance_per_depth, dtype=float)

    @property
    def volume_fraction(self):
        return np.asarray(self.optimization.volume_fraction, dtype=float)

    @property
    def relative_update(self):
        return np.asarray(self.optimization.relative_update, dtype=float)

    @property
    def optimality_residual(self):
        return np.asarray(self.optimization.optimality_residual, dtype=float)

    @property
    def iteration_count(self) -> int:
        return int(self.optimization.iteration_count)

    @property
    def reason(self) -> str:
        return str(self.optimization.reason)

    @property
    def maximum_displacement(self) -> float:
        """m: the largest |u| of the final design."""
        return float(np.linalg.norm(np.asarray(self.displacement, dtype=float), axis=1).max())

    def arrays(self) -> dict:
        mesh = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
                "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64)}
        return {**mesh, **{k: np.asarray(getattr(self.optimization, k), dtype=float) for k in FIELDS if k not in mesh}}

    def summary(self) -> dict:
        from .thermal_regions import depth_03
        vo, ta = results_common.value_object, results_common.tagged_array
        doc = self.doc
        name, p, _path = common.entry(doc)
        maps = results_common.field_maps({k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1],
                                              "shape": list(a.shape), "components": FIELDS[k][2]}
                                          for k, a in self.arrays().items()})
        del maps["field_time_axes"]
        areas, regions = self.mesh.areas(), np.asarray(self.mesh.regions)
        v, c = parameters(p), self.compliance_per_depth
        updates = self.relative_update
        body = p.get("body_force_density")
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
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "study": {"type": "single"},
               "plane": p["plane"],
               "prescribed_displacement": {t: {k: vo(x, "prescribed_displacement") for k, x in comps.items()}
                                           for t, comps in p["prescribed_displacement"].items()},
               "traction": {t: ta(x, "traction") for t, x in (p.get("traction") or {}).items()},
               "body_force_density": None if body is None else ta(body, "body_force_density"),
               "optimization": {**{k: v[k] for k in DEFAULTS}, "target_volume_fraction": v["volume_fraction"],
                                "filter_radius": vo(v["filter_radius"], "filter_radius")},
               "iteration_count": self.iteration_count,
               "reason": self.reason,
               "initial_compliance_per_depth": vo(c[0], "compliance_per_depth"),
               "compliance_per_depth": vo(c[-1], "compliance_per_depth"),
               "final_volume_fraction": float(self.volume_fraction[-1]),
               "last_relative_update": float(updates[-1]) if len(updates) else None,
               "optimality_residual": {"value": float(self.optimality_residual[-1]),
                                       "meaning": OPTIMALITY_RESIDUAL_MEANING},
               "maximum_displacement": vo(self.maximum_displacement, "maximum_displacement")}
        depth = depth_03(doc)
        if depth is not None:
            out["initial_compliance"] = vo(c[0] * depth, "compliance")
            out["compliance"] = vo(c[-1] * depth, "compliance")
        results_common.dumps_summary(out)
        return out


def summary_topology2d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p, path = common.entry(doc)
    v = parameters(p)
    held = {t: "".join(c) for t, c in p["prescribed_displacement"].items()}
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: minimum-compliance topology optimization of a 2d solid, plane {p['plane']} (SIMP, density "
        "filter, optimality criteria; P1)",
        f"  component {doc.component.name}: {len(doc.component.features)} feature(s); element_size "
        f"{_authored(doc, 'mesh.element_size')}",
        f"  volume fraction {v['volume_fraction']:g}, filter radius {_authored(doc, f'{path}.filter_radius')}, "
        f"penalization {v['penalization_exponent']:g}, at most {v['iteration_limit']} update(s)",
        f"  supports {held}; loads {sorted(p.get('traction') or {})}"
        + (" and a body force" if p.get("body_force_density") is not None else ""),
        f"  result: {RESULT_FORMAT}"])


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({TYPE}), precedence=76,
    validate=validate_topology2d, run=run_topology2d, summary=summary_topology2d,
    result_types=(Topology2DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for mechanics.topology2d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
