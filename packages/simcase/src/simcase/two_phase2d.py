# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``flow.two_phase2d``: incompressible two-phase flow with surface tension and a level-set interface in 2D, per
metre of depth.

A format 0.3 document with one version 1 component of dimension ``2d`` is meshed by ``mesh.element_size`` on the
region route of the flow kinds. A void feature is an obstacle; its border is a boundary. The solve is galerkin's
``level_set.solve_two_phase_flow`` (P2 level set on Taylor–Hood P2/P1 triangles, BDF2 with Newton per step).

- ``phases``: ``{"inside": m, "outside": m}``, two different local materials, each with ``mass_density`` and
  ``dynamic_viscosity`` (> 0): a number, or ``"physmat:liquid_water_vs_temperature"`` /
  ``"physmat:dry_air_vs_temperature"``, evaluated at the entry's ``reference_temperature`` (never extrapolated).
  "Inside" is the engine's phi < 0 and comes first in every engine pair.
- ``initial_interface``: exactly one of ``{"regions": [names]}`` (the union of these regions; they carry
  ``phases.inside`` and every other region ``phases.outside``), ``{"circle": {"centre", "radius"}}`` or
  ``{"rectangle": {"corners": [[x0, y0], [x1, y1]]}}`` (every region then carries ``phases.outside``). phi is a
  signed distance in m at the P2 dofs (the nodes, then the edge midpoints), negative inside; the kind does not
  redistance it.
- ``surface_tension`` (sigma >= 0, N/m) and ``gravitational_acceleration`` (a 2-vector) are required.
- Boundaries: ``prescribed_velocity {name: vector}`` (constants), ``slip [names]`` (the engine's ``slip_walls``),
  ``traction_free [names]``; every other exterior boundary is a no-slip wall, listed by ``I-DEFAULT-WALL``.
- The engine's options under the engine's names; absent, the engine's own default applies (``ENGINE_DEFAULTS``),
  and the summary records the values used.
- Field output: ``save_every`` (default 1) or ``output_times``, not both; time[0] and the last instant are always
  kept.

Checked before the solve: the engine's time and thickness rules (uniform times; 1.5 h at most a tenth of the
domain's smaller side), then the explicit capillary bound sqrt(rho_mean h^3 / (2 pi sigma)) with h the longest
mesh edge (``E-CAPILLARY-TIME-STEP``; the engine is not called), the interface band (``W-INTERFACE-BAND`` when
3 eps exceeds the smallest inner radius of the inside pieces) and the size of the kept fields (2 GiB). The engine's
eps = 1.5 h uses the longest edge of the whole mesh, so a local refinement does not thin the interface.

In a box with walls only, the engine pins the pressure at node 0 and then shifts it to zero mean over the domain;
``pressure_jump`` does not depend on that level. See docs/packages/simcase/two_phase_flow.md.
"""

from __future__ import annotations

import re
import time
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import em_axisymmetric as common
from . import flow2d, results_common
from . import transient_flow as tf
from .diagnostics import DocumentError
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "flow.two_phase2d"
RESULT_FORMAT = "flow.two_phase2d-result-v1"
FIELD_LAYOUT = "two-phase2d-p2-level-set-taylor-hood-p2p1-v1"
PHASE_KEYS = ("mass_density", "dynamic_viscosity")
INTERFACE_FORMS = ("regions", "circle", "rectangle")
BOUNDARY_KEYS = ("prescribed_velocity", "slip", "traction_free")
MAXIMUM_TIMES = tf.MAXIMUM_TIMES
MAXIMUM_FIELD_BYTES = tf.MAXIMUM_FIELD_BYTES
#: the engine's interface thickness eps = 1.5 h (h the longest mesh edge) and its uniform-time rule
THICKNESS = 1.5
UNIFORM = 1e-12
#: the band of W-INTERFACE-BAND: 3 eps against the smallest inner radius of the inside pieces
BAND = 3.0
#: W-MASS-LOSS fires above this largest relative area change; above MASS_LOSS_NOTE the summary gives the number
MASS_LOSS_WARNING = 1e-2
MASS_LOSS_NOTE = 1e-3
#: pressure_jump needs at least this many vertices on each side (phi < -3 eps, phi > 3 eps)
PRESSURE_VERTICES = 20
#: an output time matches a study instant to this fraction of the step
OUTPUT_TIME_TOLERANCE = 1e-9
#: the engine's defaults (galerkin.level_set.solve_two_phase_flow at the pinned engine); the document's value wins
ENGINE_DEFAULTS = {"surface_tension_force": "laplace_beltrami", "redistancing": "geometric",
                   "redistance_when": "always", "reinitialization_interval": 1, "area_correction": False,
                   "surface_tension_scheme": "explicit", "newton_jacobian": "exact", "capillary_time_step": "refuse"}
ENGINE_CHOICES = {"surface_tension_force": ("laplace_beltrami", "balanced"),
                  "redistancing": ("geometric", "interface_preserving", "p2_closest"),
                  "redistance_when": ("always", "gradient"), "surface_tension_scheme": ("explicit", "semi_implicit"),
                  "newton_jacobian": ("exact", "reused"), "capillary_time_step": ("refuse", "warn")}
LIMITS = "stage A: no wall wetting (contact angles and Navier slip) and no Marangoni stress"
REFUSED = {
    "initial_velocity": "documents start at rest",
    "traction": "a boundary is traction-free by name (traction_free [names]); a traction value is not taken",
    "body_force_density": "the only body force is gravity, rho(phi) g (gravitational_acceleration)",
    "element_order": "the engine is Taylor–Hood P2–P1 with a P2 level set only",
    "model": "the flow is always two-phase incompressible Navier–Stokes; there is no model to choose",
    "turbulence": "the flow is laminar: no turbulence model is solved here",
    "coordinate_system": "the kind is planar (per metre of depth) only",
    "mass_density": "each phase takes it from materials.<m>",
    "dynamic_viscosity": "each phase takes it from materials.<m>",
    "marangoni": "Marangoni stress needs a temperature callback, which a document cannot write",
    "surface_tension_gradient": "Marangoni stress needs a temperature callback, which a document cannot write",
    "surface_tension_temperature_coefficient": "Marangoni stress needs a temperature callback, which a document "
                                               "cannot write",
    "temperature": "the kind solves no temperature",
}
WETTING = "contact angles and Navier slip need galerkin's wetting options, not in this release"
STAGE_B_KEYS = ("wall_wetting", "contact_angle", "navier_slip", "slip_length", "wall_velocity")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def two_phase2d_slots():
    """The physics slots of ``flow.two_phase2d`` (``simcase.slots``), data only."""
    p = "physics.*{" + TYPE + "}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def lst(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["LIST"], **extra}

    def leaf(key, kind, **extra):
        return {"pattern": f"{p}.{key}", "kind": kind, **extra}

    def default(key):
        return {"default": ENGINE_DEFAULTS[key], "default_reason": "the engine's default "
                "(galerkin.level_set.solve_two_phase_flow)"}

    out = [leaf("type", "enum", values=[TYPE], required=True),
           obj("phases", required=True), leaf("phases.inside", "string", required=True),
           leaf("phases.outside", "string", required=True),
           obj("initial_interface", required=True),
           lst("initial_interface.regions"), leaf("initial_interface.regions[]", "string"),
           obj("initial_interface.circle"),
           q("initial_interface.circle.centre", "position", ("SL", "TA"), required=True),
           q("initial_interface.circle.radius", "radius", required=True),
           obj("initial_interface.rectangle"),
           lst("initial_interface.rectangle.corners", required=True),
           q("initial_interface.rectangle.corners[]", "position", ("SL", "TA")),
           q("surface_tension", "surface_tension", required=True),
           q("gravitational_acceleration", "gravitational_acceleration", ("SL", "TA"), required=True),
           q("reference_temperature", "reference_temperature"),
           obj("prescribed_velocity"), *tf._value_slots(f"{p}.prescribed_velocity.*", "velocity", 2),
           lst("slip"), leaf("slip[]", "string"),
           lst("traction_free"), leaf("traction_free[]", "string"),
           {**leaf("reinitialization_interval", "index"), **default("reinitialization_interval")},
           {**leaf("area_correction", "bool"), **default("area_correction")},
           leaf("save_every", "index"),
           q("output_times", "time", ("TA",))]
    out += [{**leaf(key, "enum", values=list(values)), **default(key)} for key, values in ENGINE_CHOICES.items()]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": f"{key}: {why}; {LIMITS}"}
            for key, why in REFUSED.items()]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": f"{key}: {WETTING}"}
            for key in STAGE_B_KEYS]
    out += [{"pattern": "materials.*", "kind": "override", "library": "none", "reads": {TYPE: list(PHASE_KEYS)}},
            {"pattern": "materials.*.surface_tension", "kind": "refused", "code": "E-CONTRACT",
             "message": f"surface_tension belongs to the pair of phases, not to one material: give it in the "
                        f"{TYPE} entry (physics.<n>.surface_tension)"},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of two-phase flow documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of two-phase flow documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of two-phase flow documents (headless)"}]
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return "geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 2d"
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension",
                f"{TYPE} takes a 2d component (planar, per metre of depth)")
    return None


# ----------------------------------------------------------------------------- materials

def _table_value(record, t_ref, where):
    """A ``temperature_table`` record at T_ref (linear between its points, never extrapolated); as
    ``thermal.buoyant2d`` evaluates its fluid tables."""
    temps = np.asarray(record["temperature"], dtype=float)
    values = np.asarray(record["values"], dtype=float)
    if not temps[0] <= t_ref <= temps[-1]:
        _refuse(f"{where}: {record.get('record', 'the table')} gives this property from {temps[0]:g} K to "
                f"{temps[-1]:g} K, and reference_temperature {t_ref:g} K is outside it (a table is never "
                "extrapolated)", where, "E-OUTSIDE-VALID")
    return float(np.interp(t_ref, temps, values))


def _is_table(value):
    return isinstance(value, dict) and value.get("model") == "temperature_table"


def material_values(doc):
    """``{"inside" | "outside": {"material", key: {"value", "source", "temperature"}}}`` in SI: every property the
    kind takes, with where it came from and the temperature a table was evaluated at."""
    _name, p, path = common.entry(doc)
    table = doc.si.get("materials") or {}
    t_ref = p.get("reference_temperature")
    out = {}
    for role in ("inside", "outside"):
        m = p["phases"][role]
        rec = table.get(m) or {}
        entry = {"material": m}
        for key in PHASE_KEYS:
            where = f"materials.{m}.{key}"
            if key not in rec:
                _refuse(f"{where}: the {role} phase {m!r} gives no {key}; {TYPE} needs mass_density and "
                        "dynamic_viscosity for each phase", where, "E-PROPERTY-MISSING")
            value = rec[key]
            if _is_table(value):
                if t_ref is None:
                    _refuse(f"{path}.reference_temperature: {where} names a temperature table "
                            f"({value.get('record', 'a table')}), which is evaluated at reference_temperature; give "
                            "it (the engine takes constants)", f"{path}.reference_temperature", "E-KEY-MISSING")
                v = _table_value(value, float(t_ref), where)
                entry[key] = {"value": v, "temperature": float(t_ref),
                              "source": f"{value.get('record', 'temperature table')} at reference_temperature"}
            elif isinstance(value, (int, float)) and not isinstance(value, bool):
                v = float(value)
                entry[key] = {"value": v, "temperature": None, "source": "document value"}
            else:
                _refuse(f"{where}: {TYPE} takes one constant value or a physmat temperature table here", where)
            if not (np.isfinite(v) and v > 0):
                _refuse(f"{where}: {key} must be a finite number > 0", where, "E-DOMAIN")
        out[role] = entry
    return out


# ----------------------------------------------------------------------------- validation

def _material_regions(h):
    """``{region name: material or None}`` of a hand-off (None for a void), the background first."""
    out = {}
    if h.background.get("material") is not None:
        out["background"] = h.background["material"]
    for r in h.regions():
        out.setdefault(r["name"], r["material"])
    return out


def interface_form(p, path):
    """``(form, value)`` of ``initial_interface``: exactly one of regions, circle and rectangle."""
    given = [k for k in INTERFACE_FORMS if k in (p.get("initial_interface") or {})]
    if len(given) != 1:
        _refuse(f"{path}.initial_interface: give exactly one of regions, circle and rectangle (given: "
                f"{', '.join(given) or 'none'})", f"{path}.initial_interface")
    return given[0], p["initial_interface"][given[0]]


def _rectangle(value, at):
    corners = [[float(c) for c in pt] for pt in value["corners"]]
    if len(corners) != 2 or any(len(pt) != 2 for pt in corners):
        _refuse(f"{at}.corners: a rectangle is two corners [[x0, y0], [x1, y1]]", f"{at}.corners", "E-VALUE-FORM")
    (x0, y0), (x1, y1) = corners
    lo, hi = (min(x0, x1), min(y0, y1)), (max(x0, x1), max(y0, y1))
    if not (hi[0] > lo[0] and hi[1] > lo[1]):
        _refuse(f"{at}.corners: the two corners span no area", f"{at}.corners", "E-DOMAIN")
    return lo, hi


def _check_phases(doc, h, p, path):
    materials = doc.si.get("materials") or {}
    phases = p["phases"]
    for role in ("inside", "outside"):
        m = phases[role]
        if m not in materials:
            _refuse(f"{path}.phases.{role}: {m!r} is not a material of materials (the phases name local records)",
                    f"{path}.phases.{role}", "E-SELECTION-UNKNOWN")
    if phases["inside"] == phases["outside"]:
        _refuse(f"{path}.phases: inside and outside are both {phases['inside']!r}; the two phases are two different "
                "materials", f"{path}.phases")
    form, value = interface_form(p, path)
    regions = _material_regions(h)
    inside = set()
    if form == "regions":
        names = list(value)
        at = f"{path}.initial_interface.regions"
        if not names:
            _refuse(f"{at}: name at least one region", at)
        if len(set(names)) != len(names):
            _refuse(f"{at}: a region is named twice", at)
        for k, rname in enumerate(names):
            if rname not in regions:
                _refuse(f"{at}[{k}]: {rname!r} is not a region (the regions are {sorted(regions)})", f"{at}[{k}]",
                        "E-SELECTION-UNKNOWN")
            if regions[rname] is None:
                _refuse(f"{at}[{k}]: {rname!r} is a void (an obstacle), not a phase", f"{at}[{k}]",
                        "E-SELECTION-UNKNOWN")
        inside = set(names)
        if inside >= {r for r, m in regions.items() if m is not None}:
            _refuse(f"{at}: every region is inside; the outside phase needs a region", at)
    elif form == "rectangle":
        _rectangle(value, f"{path}.initial_interface.rectangle")
    for rname, m in regions.items():
        if m is None:
            continue
        want = phases["inside"] if rname in inside else phases["outside"]
        if m != want:
            why = ("a region of initial_interface.regions" if rname in inside else
                   "a region outside the initial interface" if form == "regions" else
                   f"every region of a {form} interface")
            _refuse(f"materials: region {rname!r} carries {m!r}, but {why} carries {want!r} (phases)", "materials")


def _check_boundaries(h, p, path):
    allowed, axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    owner = {}
    for bname, value in (p.get("prescribed_velocity") or {}).items():
        at = f"{path}.prescribed_velocity.{bname}"
        common.check_boundary_name(bname, at, allowed, axis, what="prescribed_velocity", interior=interior)
        if isinstance(value, dict):
            _refuse(f"{at}: a prescribed velocity is a vector of constants here; time tables are not taken", at)
        tf.check_vector(value, at, "prescribed_velocity", 2)
        owner[bname] = "prescribed_velocity"
    for key in ("slip", "traction_free"):
        for i, bname in enumerate(common.check_boundary_list(p, key, path, allowed, axis, what=key,
                                                             interior=interior)):
            if bname in owner:
                at = f"{path}.{key}[{i}]"
                _refuse(f"{at}: {bname!r} is also in {owner[bname]}; give each boundary one condition", at)
            owner[bname] = key


def output_indices(times, p, path):
    """The kept instants of ``times``: time[0], every ``save_every``-th and the last, or time[0], the instants of
    ``output_times`` (each a study instant to 1e-9 of the step) and the last."""
    n = len(times)
    if p.get("output_times") is not None:
        dt = float(times[1] - times[0])
        keep = {0, n - 1}
        for k, t in enumerate(p["output_times"]):
            i = int(np.argmin(np.abs(times - float(t))))
            if abs(float(times[i]) - float(t)) > OUTPUT_TIME_TOLERANCE * dt:
                at = f"{path}.output_times"
                _refuse(f"{at}: {float(t):g} s (entry {k}) is not a study instant (to {OUTPUT_TIME_TOLERANCE:g} of the "
                        "step)", at)
            keep.add(i)
        return sorted(keep)
    every = int(p.get("save_every") or 1)
    keep = list(range(0, n, every))
    if keep[-1] != n - 1:
        keep.append(n - 1)
    return keep


def _check_study(doc, p, path):
    from .transient_thermal_contract import study_times_03
    if doc.si["study"].get("type") != "transient":
        _refuse(f'study: {TYPE} takes {{"type": "transient", "time": [...]}}', "study.type")
    t = np.asarray(study_times_03(doc), dtype=float)
    if len(t) > MAXIMUM_TIMES:
        _refuse(f"study.time: {len(t):,} instants; {TYPE} takes at most {MAXIMUM_TIMES:,}", "study.time", "E-DOMAIN")
    if len(t) < 2:
        _refuse("study.time: give at least two instants", "study.time", "E-DOMAIN")
    dt = np.diff(t)
    if np.any(dt <= 0) or np.max(np.abs(dt - dt[0])) > UNIFORM * dt[0]:
        _refuse("study.time: the engine takes uniformly spaced, increasing instants (to 1e-12 relative): its BDF2 has "
                "a fixed step", "study.time", "E-DOMAIN")
    if p.get("save_every") is not None and p.get("output_times") is not None:
        _refuse(f"{path}.output_times: give save_every or output_times, not both", f"{path}.output_times")
    if p.get("save_every") is not None and int(p["save_every"]) < 1:
        _refuse(f"{path}.save_every: an integer >= 1", f"{path}.save_every", "E-DOMAIN")
    output_indices(t, p, path)
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")


def validate(doc) -> None:
    from .geometry import dropped_features
    from .thermal_regions import handoff_03, mesh_controls_03, region_mesh_settings_03
    if doc.si is None:
        _refuse(f'{TYPE} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    _name, p, path = common.entry(doc)
    if not doc.is_version_1 or doc.component.dimension != "2d":
        _refuse(f"{TYPE} takes a version 1 geometry block with one 2d component", "geometry")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    region_mesh_settings_03(doc, f"a {TYPE} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        _refuse(f"{where}.background.material: {TYPE} needs a background material (a phase); an obstacle is a void "
                "feature", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped) + f" A {TYPE} document refuses a feature that contributes nothing.",
                f"{where}.features")
    mesh_controls_03(doc, h)
    _check_phases(doc, h, p, path)
    material_values(doc)
    _check_boundaries(h, p, path)
    flow2d._vector(p["gravitational_acceleration"], f"{path}.gravitational_acceleration", "gravitational_acceleration")
    sigma = float(p["surface_tension"])
    if not (np.isfinite(sigma) and sigma >= 0):
        _refuse(f"{path}.surface_tension: a finite number >= 0 (N/m)", f"{path}.surface_tension", "E-DOMAIN")
    _check_study(doc, p, path)


# ----------------------------------------------------------------------------- geometry of the level set

def _edges(triangles):
    """The P2 edges in galerkin's order (sorted vertex pairs, np.unique) and each triangle's edges (0 1), (1 2),
    (2 0) as indices into them."""
    tri = np.asarray(triangles, dtype=np.int64)
    local = np.sort(np.stack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]], axis=1), axis=2)
    edges, inverse = np.unique(local.reshape(-1, 2), axis=0, return_inverse=True)
    return edges, inverse.reshape(-1, 3)


#: the 4 sub-triangles of a P2 triangle, as local dofs (vertices 0-2, then edges (0 1), (1 2), (2 0)), as galerkin
SUB = np.array([[0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5]])


@dataclass
class Dofs:
    """The P2 dofs of a mesh as galerkin numbers them: coordinates (the nodes, then the edge midpoints), the edges,
    each triangle's six dofs and the dofs of its four sub-triangles."""
    coords: np.ndarray
    edges: np.ndarray
    cells: np.ndarray
    sub: np.ndarray

    @classmethod
    def of(cls, mesh):
        p = np.asarray(mesh.nodes, dtype=float)
        edges, local = _edges(mesh.triangles)
        coords = np.concatenate([p, 0.5 * (p[edges[:, 0]] + p[edges[:, 1]])])
        cells = np.concatenate([np.asarray(mesh.triangles, dtype=np.int64), len(p) + local], axis=1)
        return cls(coords, edges, cells, cells[:, SUB].reshape(-1, 3))


def longest_edge(mesh) -> float:
    """h of the engine: the longest edge of the whole mesh (galerkin.level_set's ``_Space.h``)."""
    p = np.asarray(mesh.nodes, dtype=float)
    tri = np.asarray(mesh.triangles)
    edges = np.linalg.norm(p[tri] - p[np.roll(tri, -1, axis=1)], axis=2)
    return float(edges.max(axis=1).max())


def capillary_bound(rho_inside, rho_outside, h, sigma) -> float:
    """The engine's explicit capillary bound sqrt(rho_mean h^3 / (2 pi sigma)), rho_mean the mean of the two
    densities (sigma > 0)."""
    return float(np.sqrt(0.5 * (rho_inside + rho_outside) * h ** 3 / (2 * np.pi * sigma)))


def circle_level_set(coords, centre, radius):
    x, y = coords[:, 0], coords[:, 1]
    return np.hypot(x - centre[0], y - centre[1]) - radius


def rectangle_level_set(coords, lo, hi):
    """The exact signed distance to the box [lo, hi], negative inside."""
    c = 0.5 * (np.asarray(lo, float) + np.asarray(hi, float))
    half = 0.5 * (np.asarray(hi, float) - np.asarray(lo, float))
    q = np.abs(coords - c) - half
    outside = np.hypot(np.maximum(q[:, 0], 0.0), np.maximum(q[:, 1], 0.0))
    inside = np.minimum(np.maximum(q[:, 0], q[:, 1]), 0.0)
    return outside + inside


def _segment_distance(points, segments, chunk=4096):
    a, b = segments[:, 0], segments[:, 1]
    d = b - a
    length2 = np.maximum(np.einsum("sd,sd->s", d, d), np.finfo(float).tiny)
    out = np.empty(len(points))
    for s in range(0, len(points), chunk):
        x = points[s:s + chunk, None, :]
        t = np.clip(np.einsum("psd,sd->ps", x - a[None], d) / length2[None], 0.0, 1.0)
        nearest = a[None] + t[..., None] * d[None]
        out[s:s + chunk] = np.sqrt(np.min(np.sum((x - nearest) ** 2, axis=2), axis=1))
    return out


def interface_edges(mesh, inside_triangles):
    """The mesh edges between an inside and an outside triangle, as (E, 2) vertex pairs."""
    tri = np.asarray(mesh.triangles, dtype=np.int64)
    edges, local = _edges(tri)
    side = np.zeros((len(edges), 2), dtype=int)                    # (inside count, outside count) per edge
    for k in range(3):
        np.add.at(side[:, 0], local[inside_triangles, k], 1)
        np.add.at(side[:, 1], local[~inside_triangles, k], 1)
    return edges[(side[:, 0] == 1) & (side[:, 1] == 1)]


def regions_level_set(mesh, dofs, inside_triangles):
    """The distance to the polygon of mesh edges between inside and outside triangles, negative at the dofs of
    inside triangles (zero on the polygon)."""
    p = np.asarray(mesh.nodes, dtype=float)
    poly = interface_edges(mesh, inside_triangles)
    d = _segment_distance(dofs.coords, p[poly])
    negative = np.zeros(len(dofs.coords), dtype=bool)
    negative[np.unique(dofs.cells[inside_triangles])] = True
    return np.where(negative, -d, d)


def _triangle_areas(coords, tri):
    a, b, c = coords[tri[:, 0]], coords[tri[:, 1]], coords[tri[:, 2]]
    return 0.5 * np.abs((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1]))


def _negative_area(area, f):
    """The area where the linear interpolant of the vertex values f (K, 3) is < 0, on triangles of ``area``."""
    neg = f < 0
    count = neg.sum(axis=1)
    out = np.where(count == 3, area, 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        one = count == 1
        if one.any():
            g = f[one]
            k = np.argmax(g < 0, axis=1)
            fa = g[np.arange(len(g)), k]
            fb, fc = g[np.arange(len(g)), (k + 1) % 3], g[np.arange(len(g)), (k + 2) % 3]
            out[one] = area[one] * fa * fa / ((fa - fb) * (fa - fc))
        two = count == 2
        if two.any():
            g = f[two]
            k = np.argmax(g >= 0, axis=1)
            fa = g[np.arange(len(g)), k]
            fb, fc = g[np.arange(len(g)), (k + 1) % 3], g[np.arange(len(g)), (k + 2) % 3]
            out[two] = area[two] * (1.0 - fa * fa / ((fa - fb) * (fa - fc)))
    return out


@dataclass(frozen=True)
class Pieces:
    """The connected inside pieces of a level set (phi < 0 on the P2 dofs, joined through the sub-triangles):
    their count, each one's area (of the piecewise-linear interpolant, exact) and inner radius (the largest -phi
    over its dofs)."""
    count: int
    areas: tuple
    inner_radii: tuple

    @property
    def smallest_area(self):
        return min(self.areas) if self.areas else None

    @property
    def smallest_inner_radius(self):
        return min(self.inner_radii) if self.inner_radii else None


def pieces(dofs, phi) -> Pieces:
    """The inside pieces of ``phi`` at the dofs of ``dofs`` (``Dofs.of(mesh)``)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    phi = np.asarray(phi, dtype=float)
    sub = dofs.sub
    f = phi[sub]
    neg = phi < 0
    n = len(phi)
    rows, cols = [], []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        both = neg[sub[:, i]] & neg[sub[:, j]]
        rows.append(sub[both, i])
        cols.append(sub[both, j])
    rows, cols = np.concatenate(rows), np.concatenate(cols)
    graph = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    _count, labels = connected_components(graph, directed=False)
    ids = np.unique(labels[neg])
    if not len(ids):
        return Pieces(0, (), ())
    index = {int(v): k for k, v in enumerate(ids)}
    radius = np.zeros(len(ids))
    np.maximum.at(radius, [index[int(v)] for v in labels[neg]], -phi[neg])
    area = _negative_area(_triangle_areas(dofs.coords, sub), f)
    cut = f.min(axis=1) < 0
    owner = labels[sub[cut][np.arange(int(cut.sum())), np.argmin(f[cut], axis=1)]]
    areas = np.zeros(len(ids))
    np.add.at(areas, [index[int(v)] for v in owner], area[cut])
    return Pieces(len(ids), tuple(float(a) for a in areas), tuple(float(r) for r in radius))


def piece_history(dofs, levels):
    """``[Pieces]`` of each level set of ``levels`` (S, N+E)."""
    return [pieces(dofs, phi) for phi in levels]


def piece_changes(counts, time):
    """``[(step, t, before, after)]`` for each output instant whose piece count differs from the previous one."""
    return [(k, float(time[k]), int(counts[k - 1]), int(counts[k])) for k in range(1, len(counts))
            if counts[k] != counts[k - 1]]


def mass_loss(area) -> float:
    """max_k |A_k - A_0| / A_0 over the study instants: against the first area, never the previous one."""
    a = np.asarray(area, dtype=float)
    return float(np.max(np.abs(a - a[0])) / a[0])


def mass_check(area, area_correction):
    """``(measure or None, warns, note)``: W-MASS-LOSS above MASS_LOSS_WARNING; with area_correction the measured
    change is zero by construction, and the corrections the engine applied are not returned by it, so the mass is
    not checked."""
    if area_correction:
        return None, False, "mass loss not checked (area_correction)"
    e = mass_loss(area)
    note = f"largest relative area change {e:.3g}" if e > MASS_LOSS_NOTE else None
    return e, e > MASS_LOSS_WARNING, note


def pressure_jump(pressure, phi_vertices, eps):
    """``{"value", "inside_vertices", "outside_vertices", "reason"}``: the mean vertex pressure at phi < -3 eps minus
    that at phi > 3 eps; null, with the reason, when either side has fewer than PRESSURE_VERTICES vertices."""
    inside = phi_vertices < -BAND * eps
    outside = phi_vertices > BAND * eps
    ni, no = int(inside.sum()), int(outside.sum())
    out = {"value": None, "inside_vertices": ni, "outside_vertices": no, "reason": None}
    if ni < PRESSURE_VERTICES or no < PRESSURE_VERTICES:
        out["reason"] = (f"{ni} vertices at phi < -3 eps and {no} at phi > 3 eps; the jump needs at least "
                         f"{PRESSURE_VERTICES} on each side")
        return out
    out["value"] = float(np.mean(pressure[inside]) - np.mean(pressure[outside]))
    return out


# ----------------------------------------------------------------------------- the mesh and the arguments

def candidate_names(doc):
    """The exterior boundary names a default wall may take: the domain sides and the exterior tags (``outer`` only
    where a void feature makes it)."""
    from .thermal_regions import boundary_names, exterior_sides, handoff_03
    h = handoff_03(doc)
    _allowed, axis = common.boundary_choices(h)
    voids = any(r["material"] is None for r in h.regions())
    tags = sorted(t for t in boundary_names(h)[0] if t != "outer" or voids)
    return [s for s in exterior_sides(h)[1] if s != axis] + tags


def _edge_set(edges):
    return {tuple(sorted(int(v) for v in e)) for e in np.asarray(edges, dtype=int).reshape(-1, 2).tolist()}


@dataclass
class Prepared:
    """What the engine call reads, and what the kind learned on the way."""
    mesh: object                         # the engine's mesh: its boundary tags are the names the kind passes
    region_mesh: object
    region_materials: dict
    dofs: Dofs
    level_set: np.ndarray
    inside_triangles: np.ndarray | None  # the regions form only
    initial_area: float
    initial_pieces: Pieces
    h: float
    eps: float
    dt: float
    bound: float | None
    default_walls: dict                  # {name: (uncovered edges, edges of the name)}
    kwargs: dict
    material_values: dict
    options: dict
    kept: list
    field_bytes: int
    mesh_seconds: float = 0.0
    notes: list = field(default_factory=list)


def _engine_mesh(region_mesh, named, defaults):
    """The engine's mesh: the region mesh with the boundary tags the kind passes only, each named tag with its own
    edges and each default wall with its edges that no named tag holds."""
    from galerkin.mesh import Mesh
    edges = {}
    for tag in named:
        edges[tag] = np.asarray(region_mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
    for tag, (free, _total) in defaults.items():
        own = np.asarray(region_mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
        edges[tag] = own[[tuple(sorted(e)) in free for e in own.tolist()]]       # in the mesh's order
    boundary = {tag: np.unique(e) for tag, e in edges.items()}
    return Mesh(np.asarray(region_mesh.nodes, float), np.asarray(region_mesh.triangles, int), boundary, edges,
                regions=np.asarray(region_mesh.regions).copy(), region_names=list(region_mesh.region_names))


def options(p):
    """The engine options used: the document's, else the engine's defaults."""
    out = dict(ENGINE_DEFAULTS)
    for key in ENGINE_DEFAULTS:
        if p.get(key) is not None:
            out[key] = p[key]
    out["reinitialization_interval"] = int(out["reinitialization_interval"])
    out["area_correction"] = bool(out["area_correction"])
    return out


def _straight_axis_wall(nodes, edges):
    ends = nodes[edges]
    d = ends[:, 1] - ends[:, 0]
    scale = np.abs(d).max()
    return bool(np.all(np.abs(d[:, 0]) <= 1e-12 * scale) or np.all(np.abs(d[:, 1]) <= 1e-12 * scale))


def prepare(doc, meshed=None) -> Prepared:
    """The engine's mesh, phi and arguments of a validated document, with every check that needs the mesh; the
    engine is not called. ``meshed`` = ``(region mesh, region materials)`` reuses a mesh."""
    from physmat.units import Diagnostic
    _name, p, path = common.entry(doc)
    if meshed is None:
        region_mesh, region_materials, seconds = common.mesh(doc)
    else:
        (region_mesh, region_materials), seconds = meshed, 0.0
    t = tf.study_times(doc)
    dt = float(np.diff(t)[0])
    opts = options(p)
    values = material_values(doc)
    nodes = np.asarray(region_mesh.nodes, dtype=float)
    # boundary names: each must have edges; a slip wall straight and parallel to an axis (the engine's rule)
    named = {}
    for key in BOUNDARY_KEYS:
        items = list(p.get(key) or {}) if key == "prescribed_velocity" else list(p.get(key) or [])
        for i, tag in enumerate(items):
            at = f"{path}.{key}.{tag}" if key == "prescribed_velocity" else f"{path}.{key}[{i}]"
            if tag not in region_mesh.boundary_edges or not len(region_mesh.boundary_edges[tag]):
                _refuse(f"{at}: no exterior mesh edge lies on {tag!r} (a side that borders a void only, or a selection "
                        "without mesh edges)", at, "E-SELECTION-UNKNOWN")
            if key == "slip" and not _straight_axis_wall(nodes, np.asarray(region_mesh.boundary_edges[tag], int)):
                _refuse(f"{at}: {tag!r} is not a straight wall parallel to the x or y axis; slip takes only such walls",
                        at)
            named[tag] = key
    covered = set()
    for tag in named:
        covered |= _edge_set(region_mesh.boundary_edges[tag])
    defaults, taken = {}, set(covered)
    for tag in candidate_names(doc):
        if tag in named or tag not in region_mesh.boundary_edges:
            continue
        total = _edge_set(region_mesh.boundary_edges[tag])
        free = total - taken
        if free:
            defaults[tag] = (free, total)
            taken |= free
    for tag, (free, total) in defaults.items():
        text = (f"boundary {tag!r} has no condition: it is a no-slip wall (velocity 0 m/s)" if len(free) == len(total)
                else f"boundary {tag!r} is partly a no-slip wall: {len(free)} of its {len(total)} edges have no "
                f"other condition")
        found = Diagnostic("I-DEFAULT-WALL", f"{path}.prescribed_velocity.{tag}", text)
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)
    mesh = _engine_mesh(region_mesh, named, defaults)
    # the engine's thickness rule, before the level set (its order)
    h = longest_edge(mesh)
    eps = THICKNESS * h
    extent = float(np.ptp(nodes, axis=0).min())
    if eps > 0.1 * extent:
        _refuse(f"mesh.element_size: the interface thickness 1.5 h = {eps:.3g} m (h = {h:.3g} m, the longest mesh "
                f"edge) exceeds a tenth of the domain's smaller side ({extent:.3g} m); refine the mesh",
                "mesh.element_size", "E-DOMAIN")
    # the level set
    dofs = Dofs.of(mesh)
    form, value = interface_form(p, path)
    inside_triangles = None
    at = f"{path}.initial_interface"
    if form == "circle":
        phi = circle_level_set(dofs.coords, [float(c) for c in value["centre"]], float(value["radius"]))
        initial_area = float(np.pi * float(value["radius"]) ** 2)
    elif form == "rectangle":
        lo, hi = _rectangle(value, f"{at}.rectangle")
        phi = rectangle_level_set(dofs.coords, lo, hi)
        initial_area = float((hi[0] - lo[0]) * (hi[1] - lo[1]))
    else:
        names = list(mesh.region_names)
        for k, rname in enumerate(value):
            if rname not in names or not np.any(np.asarray(mesh.regions) == names.index(rname)):
                _refuse(f"{at}.regions[{k}]: region {rname!r} has no triangles in the mesh", f"{at}.regions[{k}]",
                        "E-SELECTION-UNKNOWN")
        ids = [names.index(r) for r in value]
        inside_triangles = np.isin(np.asarray(mesh.regions), ids)
        phi = regions_level_set(mesh, dofs, inside_triangles)
        initial_area = float(_triangle_areas(nodes, np.asarray(mesh.triangles)[inside_triangles]).sum())
    if not (np.any(phi < 0) and np.any(phi > 0)):
        _refuse(f"{at}: the level set has one sign at every dof ({'inside' if np.all(phi <= 0) else 'outside'} "
                "everywhere); the interface must lie in the domain with both phases present", at)
    exterior = np.concatenate([np.asarray(e, int).reshape(-1, 2) for e in mesh.boundary_edges.values()])
    edge_index = {tuple(e): k for k, e in enumerate(dofs.edges.tolist())}
    on = np.unique(np.concatenate([exterior.ravel(), [len(nodes) + edge_index[tuple(sorted(e))]
                                                      for e in exterior.tolist()]]))
    if inside_triangles is not None:
        touches = bool(interface_edges_exterior(mesh, inside_triangles).any())
    else:
        touches = bool(np.any(phi[on] <= 0))
    if touches:
        _refuse(f"{at}: the inside phase touches an exterior boundary; in this release (no wall wetting) it must "
                "lie inside the domain, off every wall and obstacle", at)
    initial_pieces = pieces(dofs, phi)
    # the capillary bound, with the engine's h and formula
    rho = (values["inside"]["mass_density"]["value"], values["outside"]["mass_density"]["value"])
    sigma = float(p["surface_tension"])
    bound = capillary_bound(rho[0], rho[1], h, sigma) if sigma else None
    if (bound is not None and dt > bound * (1 + 1e-12) and opts["surface_tension_scheme"] == "explicit"
            and opts["capillary_time_step"] == "refuse"):
        _refuse(f"study.time: the time step dt = {dt:.6g} s exceeds the explicit capillary bound dt_max = "
                f"sqrt(rho_mean h^3 / (2 pi sigma)) = {bound:.6g} s (rho_mean = {0.5 * (rho[0] + rho[1]):.6g} kg/m^3, "
                f"the mean of the two densities; h = {h:.6g} m, the longest mesh edge; sigma = {sigma:.6g} N/m): "
                "spurious currents would grow without bound. Use a step of at most dt_max, or set "
                f"capillary_time_step \"warn\" to run it anyway", "study.time", "E-CAPILLARY-TIME-STEP")
    # the band: 3 eps against the thinnest inside piece
    r_min = initial_pieces.smallest_inner_radius
    if r_min is not None and BAND * eps > r_min:
        _note_band(doc, f"the band 3 eps = {BAND * eps:.3g} m (eps = 1.5 h, h = {h:.3g} m the longest mesh edge) "
                        f"exceeds the inner radius of the thinnest inside piece, r_min = {r_min:.3g} m (the largest "
                        "-phi over the piece): the drop is too small or too thin for the mesh; refine it "
                        "(a smaller mesh.element_size: a local refinement does not thin the interface)")
    # the kept fields
    keep = output_indices(t, p, path)
    n, e = len(nodes), len(dofs.edges)
    size = 8 * len(keep) * (3 * (n + e) + n)
    if size > MAXIMUM_FIELD_BYTES:
        _refuse(f"{path}: the kept fields would take about {size / 1024 ** 3:.3g} GiB ({len(keep):,} of {len(t):,} "
                f"instants keep fields); the limit is {MAXIMUM_FIELD_BYTES / 1024 ** 3:g} GiB. Raise save_every, take "
                "fewer output times or a coarser mesh.", path, "E-DOMAIN")
    prescribed = {tag: tuple(float(c) for c in v) for tag, v in (p.get("prescribed_velocity") or {}).items()}
    prescribed.update({tag: (0.0, 0.0) for tag in defaults})       # first written keeps a shared point
    mu = (values["inside"]["dynamic_viscosity"]["value"], values["outside"]["dynamic_viscosity"]["value"])
    kwargs = {"time": t, "initial_level_set": phi, "mass_density": rho, "dynamic_viscosity": mu,
              "surface_tension": sigma,
              "gravitational_acceleration": tuple(float(c) for c in p["gravitational_acceleration"]),
              "prescribed_velocity": prescribed or None, "slip_walls": list(p.get("slip") or []) or None,
              **opts}
    return Prepared(mesh, region_mesh, region_materials, dofs, phi, inside_triangles, initial_area, initial_pieces,
                    h, eps, dt, bound, defaults, kwargs, values, opts, keep, size, seconds)


def interface_edges_exterior(mesh, inside_triangles):
    """For the regions form: True for each exterior mesh edge that borders an inside triangle."""
    tri = np.asarray(mesh.triangles, dtype=np.int64)
    edges, local = _edges(tri)
    count = np.zeros(len(edges), dtype=int)
    np.add.at(count, local.ravel(), 1)
    inside = np.zeros(len(edges), dtype=bool)
    inside[local[inside_triangles].ravel()] = True
    return (count == 1) & inside


def _note_band(doc, text):
    from physmat.units import Diagnostic
    found = Diagnostic("W-INTERFACE-BAND", "mesh.element_size", text)
    if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
        doc.diagnostics.append(found)


# ----------------------------------------------------------------------------- engine warnings

def _pattern(template):
    """A regular expression of a str.format template: its literal text, any value in each field."""
    parts = re.split(r"\{[^{}]*\}", template)
    return ".+?".join(re.escape(part) for part in parts)


#: the code of an engine warning that has no code of its own
ENGINE_WARNING = "W-ENGINE-WARNING"


def engine_warning_message(text, count):
    """The W-ENGINE-WARNING message: the engine's text verbatim, then how many times it was warned."""
    return f"galerkin.level_set warned {count} time(s): {text}"


def engine_warning_code(text):
    """The code of one warning of galerkin.level_set, matched against the engine's own templates; an engine warning
    that matches none is ``W-ENGINE-WARNING``, kept with its text verbatim, never dropped and never fatal."""
    from galerkin import level_set
    if re.match(_pattern(level_set.CAPILLARY_TIME_STEP_WARNING) + "(" + re.escape(level_set.SEMI_IMPLICIT_NOTE)
                + ")?$", text):
        return "W-CAPILLARY-TIME-STEP"
    if re.match(_pattern(level_set.BAND_RADIUS_WARNING) + "$", text):
        return "W-INTERFACE-BAND"
    return ENGINE_WARNING


def _failure(exc, path, t):
    history = getattr(exc, "history", ())
    index = getattr(exc, "time_index", None)
    last = f", last normalized residual {history[-1]:.3e}" if history else ""
    at = f" (t = {t[index]:.6g} s)" if index is not None and 0 <= index < len(t) else ""
    raise DocumentError(f"{path}: the two-phase flow did not converge at the step to time index {index}{at}"
                        f"{last}: {exc}. No result is written; a smaller time step may help", path=path,
                        code="E-DOMAIN") from exc


def cost_line(prep):
    n, e = len(prep.mesh.nodes), len(prep.dofs.edges)
    steps = len(prep.kwargs["time"]) - 1
    return (f"unknowns: {2 * (n + e) + n:,} (P2 velocity, P1 pressure) and {n + e:,} level-set dofs; {steps:,} steps, "
            "each a level-set advection, a redistancing and a Newton solve of the flow (the engine records 5.8 to "
            "9 s per step at h = 1/40)")


def run(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    _name, _p, path = common.entry(doc)
    prep = prepare(doc)
    if verbose:
        print(cost_line(prep))
    from galerkin.level_set import TwoPhaseFlowConvergenceError, solve_two_phase_flow
    start = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            solved = solve_two_phase_flow(prep.mesh, **prep.kwargs)
        except TwoPhaseFlowConvergenceError as exc:
            _failure(exc, path, prep.kwargs["time"])
        except ValueError as exc:
            common.solver_refusal(exc, path)
    seconds = time.perf_counter() - start
    result = TwoPhaseRunResult(doc, prep, solved, {"mesh": prep.mesh_seconds, "solve": seconds}, [])
    result.add_warnings(caught)
    printed = [doc.summary(), *result.result_lines()]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- results

@dataclass
class TwoPhaseRunResult:
    """A flow.two_phase2d result in SI, per metre of depth: ``solved`` is galerkin's TwoPhaseFlowResult and
    ``prepared`` the engine's mesh and arguments."""
    doc: Document
    prepared: Prepared
    solved: object
    timings: dict
    log: list
    warnings: list = field(default_factory=list)

    physics_type = TYPE
    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def add_warnings(self, caught):
        from physmat.units import Diagnostic
        _name, _p, path = common.entry(self.doc)
        notes = []
        other = {}                                    # an uncoded engine text -> how many times it was warned
        for w in caught:
            if not issubclass(w.category, RuntimeWarning) or Path(w.filename).name not in (
                    "two_phase2d.py", "level_set.py"):
                warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
                continue
            text = str(w.message)
            code = engine_warning_code(text)
            if code == ENGINE_WARNING:
                other[text] = other.get(text, 0) + 1
                continue
            where = "mesh.element_size" if code == "W-INTERFACE-BAND" else path
            notes.append(Diagnostic(code, where, text))
        for text, count in other.items():
            notes.append(Diagnostic(ENGINE_WARNING, path, engine_warning_message(text, count)))
        s = self.solved
        _e, warns, _note = mass_check(s.area, self.prepared.options["area_correction"])
        if warns:
            notes.append(Diagnostic("W-MASS-LOSS", path,
                                    f"the inside phase's area changes by up to {_e:.3g} of its initial area (above "
                                    f"{MASS_LOSS_WARNING:g}): its mass is not conserved; refine the mesh, take a "
                                    "smaller step or redistance more often"))
        kept = self.prepared.kept
        counts = [self.pieces[k].count for k in range(len(kept))]
        for step, t, before, after in piece_changes(counts, np.asarray(s.time)[kept]):
            notes.append(Diagnostic("W-INTERFACE-PIECES", path,
                                    f"the inside phase has {after} connected piece(s) at t = {t:.6g} s (output "
                                    f"instant {kept[step]}), {before} at the output instant before: pieces merged or "
                                    "vanished"))
        for d in notes:
            if not any(x.code == d.code and x.path == d.path and (d.code != ENGINE_WARNING or x.message == d.message)
                       for x in self.doc.diagnostics):
                self.doc.diagnostics.append(d)
        self.warnings = notes

    @property
    def pieces(self):
        """``[Pieces]`` at each kept instant."""
        if getattr(self, "_pieces", None) is None:
            levels = np.asarray(self.solved.level_set)[self.prepared.kept]
            self._pieces = piece_history(self.prepared.dofs, levels)
        return self._pieces

    def rise_velocity(self):
        g = np.asarray(self.prepared.kwargs["gravitational_acceleration"], dtype=float)
        norm = float(np.linalg.norm(g))
        if norm == 0:
            return None
        return np.asarray(self.solved.mean_velocity) @ (-g / norm)

    def pressure_jumps(self):
        """pressure_jump at each instant k >= 1 (the engine has no pressure at time[0])."""
        s = self.solved
        n = len(self.prepared.mesh.nodes)
        levels = np.asarray(s.level_set)
        return [pressure_jump(np.asarray(s.pressure)[k - 1], levels[k, :n], self.prepared.eps)
                for k in range(1, len(s.time))]

    def arrays(self) -> dict:
        s, prep = self.solved, self.prepared
        keep = prep.kept
        return {"node_coordinates": np.asarray(prep.mesh.nodes, float),
                "triangles": np.asarray(prep.mesh.triangles, np.int64),
                "edges": np.asarray(s.edges, np.int64), "time": np.asarray(s.time, float),
                "kept_time_index": np.asarray(keep, np.int64),
                "velocity": np.asarray(s.velocity, float)[keep],
                "pressure": np.asarray(s.pressure, float)[[k - 1 for k in keep if k >= 1]],
                "level_set": np.asarray(s.level_set, float)[keep]}

    def field_specs(self) -> dict:
        a = self.arrays()

        def spec(name, quantity, location, components=False, axis=None):
            out = {"quantity": quantity, "location": location, "shape": list(a[name].shape)}
            if components:
                out["components"] = ["x", "y"]
            if axis is not None:
                out["time_axis"] = axis
            return out
        return {"node_coordinates": spec("node_coordinates", "node_coordinates", "vertices", True),
                "triangles": spec("triangles", None, "triangle_connectivity"),
                "edges": spec("edges", None, "edge_connectivity"),
                "time": spec("time", "time", "requested_times", False, "time"),
                "kept_time_index": spec("kept_time_index", None, "kept_instants"),
                "velocity": spec("velocity", "velocity", "p2_nodes_then_edge_midpoints", True, "kept_time_index"),
                "pressure": spec("pressure", "pressure", "vertices", False, "kept_time_index[1:]"),
                "level_set": spec("level_set", "level_set", "p2_nodes_then_edge_midpoints", False,
                                  "kept_time_index")}

    def kept_note(self) -> str:
        _name, p, _path = common.entry(self.doc)
        n = len(self.solved.time)
        how = "at output_times" if p.get("output_times") is not None else f"every {int(p.get('save_every') or 1)}"
        return f"{len(self.prepared.kept)} of {n} instants keep fields ({how})"

    def result_lines(self) -> list:
        s, prep = self.solved, self.prepared
        area = np.asarray(s.area)
        lines = [(f"mesh: {len(prep.mesh.triangles)} triangles, h = {prep.h:.4g} m (longest edge), eps = "
                  f"{prep.eps:.4g} m; {len(s.time) - 1} steps of {prep.dt:.4g} s; {self.kept_note()}"),
                 f"area: {area[0]:.8g} -> {area[-1]:.8g} m^2 (relative change {(area[-1] - area[0]) / area[0]:+.3g})"]
        if prep.bound is not None:
            lines.append(f"capillary bound {prep.bound:.4g} s; dt/dt_max = {prep.dt / prep.bound:.3g}")
        return lines

    def summary(self) -> dict:
        ta, vo = results_common.tagged_array, results_common.value_object
        doc, s, prep = self.doc, self.solved, self.prepared
        name, _p, _path = common.entry(doc)
        area = np.asarray(s.area, float)
        rise = self.rise_velocity()
        e, _warns, note = mass_check(area, prep.options["area_correction"])
        mu_max = max(prep.kwargs["dynamic_viscosity"])
        sigma = prep.kwargs["surface_tension"]
        kept_pieces = self.pieces
        rho_in = prep.kwargs["mass_density"][0]
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "coordinate_system": "cartesian",
               "region_materials": dict(prep.region_materials),
               "phases": {"inside": prep.material_values["inside"]["material"],
                          "outside": prep.material_values["outside"]["material"]},
               "material_values": prep.material_values,
               "engine_options": dict(prep.options),
               "default_walls": sorted(prep.default_walls),
               "mesh": {"triangles": len(prep.mesh.triangles), "longest_edge": vo(prep.h, "length"),
                        "interface_thickness": vo(prep.eps, "length")},
               "time_step": vo(prep.dt, "time_step"),
               "capillary_bound": None if prep.bound is None else vo(prep.bound, "time_step"),
               "time_step_over_bound": None if prep.bound is None else float(prep.dt / prep.bound),
               "viscous_capillary_time": None if not sigma else float(mu_max * prep.h / sigma),
               "time": ta(s.time, "time"),
               "area": ta(area, "area"),
               "relative_area_change": ta((area - area[0]) / area[0], "relative_area_change"),
               "mass_loss": {"largest_relative_area_change": e, "note": note,
                             "area_corrected": prep.options["area_correction"]},
               "centroid": ta(s.centroid, "centroid"),
               "mean_velocity": ta(s.mean_velocity, "mean_velocity"),
               "rise_velocity": (ta(rise, "rise_velocity") if rise is not None else
                                 {"note": "absent: no gravity (gravitational_acceleration is zero)"}),
               "circularity": ta(s.circularity, "circularity"),
               "mass_per_depth": ta(rho_in * area, "mass_per_depth"),
               "pressure_jump": self.pressure_jumps(),
               "pressure_time_axis": "pressure_jump[k] belongs to time[k + 1]",
               "pressure_level": "with walls only the engine pins the pressure at node 0, then shifts it to zero mean "
                                 "over the domain; pressure_jump does not depend on the level",
               "inside_pieces": {"time_index": list(prep.kept), "count": [pc.count for pc in kept_pieces],
                                 "smallest_area": [pc.smallest_area for pc in kept_pieces]},
               "newton_residuals": [float(r) for r in s.newton_residuals],
               "redistance_fallbacks": [int(k) for k in s.redistance_fallbacks],
               "fields_kept": self.kept_note(),
               "save_fields": doc.si["results"]["save_fields"]}
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{TYPE} output already contains result paths: {', '.join(existing)}; choose a "
                                  "fresh output directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        if self.doc.si["results"]["save_fields"]:
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(RESULT_FORMAT),
                                field_layout=np.array(FIELD_LAYOUT),
                                metadata_json=results_common.metadata_json(summary))
        return outdir


def summary_text(doc) -> str:
    doc.validate()
    name, p, _path = common.entry(doc)
    form, _value = interface_form(p, f"physics.{name}")
    times = doc.si["study"]["time"]
    named = (list(p.get("prescribed_velocity") or {}) + list(p.get("slip") or [])
             + list(p.get("traction_free") or []))
    lines = [f"{doc.si['name']} (openphysics 0.3)",
             (f"  physics {name}: {TYPE}, transient two-phase incompressible flow with surface tension (level set, "
              "Taylor–Hood), per metre of depth"),
             f"  phases: inside {p['phases']['inside']}, outside {p['phases']['outside']}; initial interface: {form}",
             (f"  surface tension {common.shown(doc, f'physics.{name}.surface_tension')}; boundaries named: "
              + (", ".join(named) or "none") + "; every other boundary a no-slip wall"),
             f"  {len(times) - 1} steps from {times[0]:g} s to {times[-1]:g} s, started at rest",
             f"  element_size {common.shown(doc, 'mesh.element_size')}"]
    return "\n".join(lines)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="two_phase2d", types=frozenset({TYPE}), precedence=83,
    validate=validate, run=run, summary=summary_text, result_types=(TwoPhaseRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a stage of two-phase flow documents; use run(document) for " + TYPE,
    slots=two_phase2d_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
