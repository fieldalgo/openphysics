# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.phase_field_fracture2d``: quasi-static phase-field brittle fracture of one ``2d`` component (headless).

Format 0.3 documents for ``galerkin.phase_field_fracture2d.solve_phase_field_fracture_2d``: one version 1 ``2d``
component (one material for the whole body; void features allowed), meshed by the region route
(``mesh.element_size``, ``mesh.controls``), per metre of depth. The document gives the regularisation
(``crack_density`` AT1 or AT2, ``split``, ``length_scale``; ``critical_energy_release_rate`` in ``materials.<m>``,
none with a default), the boundary data of ``mechanics.elasticity2d`` regions (``prescribed_displacement``,
``traction``), all multiplied by each of ``load_factors``, and straight ``initial_cracks``: the damage is held at 1
on every node within the longest edge r of the triangles a segment crosses, each end inside the body moved in by r
(so the held crack is as long as written); the triangles the held part crosses are broken.

Warnings and refusals: ``W-RESOLUTION`` (path ``mesh``) before the solve when the longest edge of the mesh exceeds
``length_scale / 2``, and at ``physics.<n>.load_factors`` for each step that leaves a damaged triangle longer than
that; the engine's coarse-mesh refusal as ``E-DOMAIN`` at ``physics.<n>.length_scale``; a step that does not
converge as ``E-PATH-STOPPED`` with the converged steps kept (``error.partial``; ``simcase run`` saves them).
``physics.<n>.accept`` ``{code: reason}`` acknowledges the warnings for ``--strict``. The history the result keeps is bounded before the solve. See docs/packages/simcase/mechanics_phase_field_fracture2d.md.
"""

from __future__ import annotations

import time
import warnings

import numpy as np

from . import em_axisymmetric as common
from . import mechanics3d as m3
from . import results_common
from .diagnostics import DocumentError
from .mechanics import CLAMPS
from .registry import PhysicsKind, register
from .schema import Document

KIND_NAME = "phase_field_fracture2d"
FRACTURE = "mechanics.phase_field_fracture2d"
TYPES = (FRACTURE,)
RESULT_FORMAT = FRACTURE + "-result-v1"
FIELD_LAYOUT = "phase-field-fracture2d-p1-node-cell-regions-v1"
COMPONENTS = ("x", "y")
MODELS = ("AT1", "AT2")
SPLITS = ("none", "volumetric-deviatoric", "spectral")
MATERIAL_KEYS = ("youngs_modulus", "poisson_ratio", "critical_energy_release_rate")
#: the most load factors and initial cracks one document gives
MAXIMUM_LOAD_FACTORS = 500
MAXIMUM_CRACKS = 20
#: the most triangles a document meshes to (checked after meshing, before the solve)
MAXIMUM_TRIANGLES = 200_000
#: bytes the per-step arrays may take before the solve: K steps x (damage N + displacement 2N + reaction 2N) x 8
MAXIMUM_HISTORY_BYTES = 400_000_000
#: largest longest-edge / length_scale ratio that resolves the damage band (the engine's RESOLUTION_LIMIT)
RESOLUTION_LIMIT = 0.5
#: a crack ran in a load step when it broke (damage at least BROKEN) a node farther than RUN_LENGTHS length scales from all that was broken before
BROKEN, RUN_LENGTHS = 0.9, 2.0
#: the crack also grew enough to pass a peak when the reaction over the load factor fell by this part in a step: on 59 random plates the smallest drop,
#: in steps of 5 %, that told no more plates whose crack does not run
STIFFNESS_DROP = 0.3
#: the part of a load factor at which nothing breaks yet
SMALL_STEP = 1e-3
#: the part by which the largest reaction may exceed the largest stored one before it is told
PEAK_TOLERANCE = 0.05
#: the engine defaults the optional keys take (echoed in defaults_applied)
DEFAULTS = {"residual_stiffness": 1e-6, "damage_tolerance": 1e-5, "energy_tolerance": 1e-8,
            "staggered_iteration_limit": 2000}
#: a crack segment within this fraction of its length of a triangle side counts as on it
CRACK_TOLERANCE = 1e-9
REACTION_SIGN = ("reaction_force_per_depth: force a prescribed displacement exerts on the body, positive along each "
                 "axis; a (node, component) that two names hold counts for the first name in prescribed_displacement")
ADVICE = "raise staggered_iteration_limit or lower the load step"
#: the advice when the step stopped inside a subproblem (an active-set cycle or sweep limit, a KKT residual, the
#: displacement Newton limit or an energy rise) rather than at the staggered iteration limit
SOLVER_ADVICE = ("the solver failed inside the step, not at staggered_iteration_limit, so raising that limit does "
                 "not help; report the document with this message")


#: the advice when the body separated under a traction
SEPARATION_ADVICE = "a traction cannot follow a crack through the body; prescribe a displacement on that boundary"


def stop_advice(reason):
    """ADVICE at the staggered iteration limit, the engine's residual_stiffness advice when it gives one,
    SEPARATION_ADVICE when the body separated, SOLVER_ADVICE otherwise."""
    if "staggered iterations" in reason:
        return ADVICE
    if "residual_stiffness 1e-4" in reason:
        return "raise residual_stiffness to 1e-4, as the message says"
    return SEPARATION_ADVICE if "separated" in reason else SOLVER_ADVICE
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y"]),
    "triangles": (None, "triangle_connectivity", None, None),
    "triangle_regions": (None, "triangles", None, None),
    "load_factor": ("load_factor", "load_steps", None, None),
    # at every converged load factor (the last row is the end of the path)
    "displacement": ("displacement", "load_steps_nodes", "load_factor", ["x", "y"]),
    "damage": ("damage", "load_steps_nodes", "load_factor", None),
    "reaction_force_per_depth": ("reaction_force_per_depth", "load_steps_nodes", "load_factor", ["x", "y"]),
    # at the end of the path
    "stress": ("stress", "triangles", None, ["stress_xx", "stress_yy", "stress_xy"]),
    # the damage the path starts from: 1 on the nodes the initial cracks hold, 0 elsewhere
    "initial_damage": ("initial_damage", "nodes", None, None),
}


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


# ----------------------------------------------------------------------------- slots

def fracture_slots():
    """The physics slots of ``mechanics.phase_field_fracture2d`` (``simcase.slots``), data only."""
    p = "physics.*{" + FRACTURE + "}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [FRACTURE], "required": True},
           {"pattern": f"{p}.plane", "kind": "enum", "values": ["stress", "strain"], "required": True},
           {"pattern": f"{p}.crack_density", "kind": "enum", "values": list(MODELS), "required": True},
           {"pattern": f"{p}.split", "kind": "enum", "values": list(SPLITS), "required": True},
           q("length_scale", "length_scale", required=True),
           q("load_factors", "load_path_factor", ("SL", "TA"), required=True),
           obj("prescribed_displacement", required=True),
           q("prescribed_displacement.*", "prescribed_displacement", ("CO",), components=list(COMPONENTS)),
           obj("traction"), q("traction.*", "traction", ("SL", "TA")),
           {"pattern": f"{p}.initial_cracks", "kind": "structural", "forms": ["LIST"]},
           obj("initial_cracks[]"),
           q("initial_cracks[].from", "position", ("SL",), required=True),
           q("initial_cracks[].to", "position", ("SL",), required=True),
           q("residual_stiffness", "residual_stiffness", ("BD",), default=DEFAULTS["residual_stiffness"],
             default_reason="the engine's residual stiffness k = 1e-6 (a broken element keeps k times its stiffness)"),
           q("damage_tolerance", "damage_tolerance", ("BD",), default=DEFAULTS["damage_tolerance"],
             default_reason="the engine's stopping rule: largest nodal damage change 1e-5"),
           q("energy_tolerance", "energy_tolerance", ("BD",), default=DEFAULTS["energy_tolerance"],
             default_reason="the engine's stopping rule: relative energy decrease 1e-8"),
           q("staggered_iteration_limit", "staggered_iteration_limit", ("BC",),
             default=DEFAULTS["staggered_iteration_limit"],
             default_reason="the engine's limit of 2000 staggered iterations per load step")]
    for key in MATERIAL_KEYS:
        out.append(refused(key, f"{FRACTURE} takes {key} from materials.<m>"))
    out += [refused("gauge_pressure", f"{FRACTURE} loads by traction (a fixed global vector); a pressure on a "
                                      "crack face is not modelled"),
            refused("body_force_density", f"{FRACTURE} takes no body force; load by traction or prescribed "
                                          "displacement"),
            refused("gravitational_acceleration", f"{FRACTURE} takes no body force; load by traction or prescribed "
                                                  "displacement"),
            refused("supports", f"{FRACTURE} holds boundaries by prescribed_displacement {{boundary: {{\"x\"?, "
                                "\"y\"?}}}}, as mechanics.elasticity2d regions do"),
            refused("force", "point loads are not supported; give a traction on a boundary"),
            refused("model", f"{FRACTURE} names its crack density AT1 or AT2 by crack_density"),
            refused("initial_damage", f"{FRACTURE} starts intact except along initial_cracks"),
            refused("edge_crack", f"a sharp edge crack is mechanics.elasticity2d's; {FRACTURE} takes initial_cracks"),
            refused("absolute_pressure", "an absolute pressure is not a load; give the gauge_pressure (the pressure "
                                         "above the surroundings)", "E-ABSOLUTE-AS-LOAD")]
    for key in ("stress_free_temperature", "prescribed_temperature", "inward_heat_flux", "convection",
                "heat_source_density", "linear_expansion_coefficient", "thermal_conductivity"):
        out.append(refused(key, f"{FRACTURE} has no heat; it is isothermal"))
    results = {"save_fields": True, "plots": False}
    out += [{"pattern": "materials.*", "kind": "override", "library": "none", "reads": {FRACTURE: list(MATERIAL_KEYS)}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of mechanics documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one load path"}]
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{FRACTURE} takes a version 1 geometry block with exactly one component, of dimension 2d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension", f"{FRACTURE} takes a 2d component (plane strain or plane "
                "stress per metre of depth)")
    return None


# ----------------------------------------------------------------------------- validation

def _entry(doc):
    return common.entry(doc)


def load_factors(p) -> list:
    return [float(v) for v in p["load_factors"]]


def options(p) -> dict:
    """The optional engine keys, given or defaulted (SI)."""
    out = {key: p.get(key, default) for key, default in DEFAULTS.items()}
    out["staggered_iteration_limit"] = int(out["staggered_iteration_limit"])
    out["residual_stiffness"] = float(out["residual_stiffness"])
    out["damage_tolerance"] = float(out["damage_tolerance"])
    out["energy_tolerance"] = float(out["energy_tolerance"])
    return out


def _domain_box(doc):
    from .thermal_regions import component_03
    _base, _block, si = component_03(doc)
    d = si["domain"]
    return float(d["xmin"]), float(d["xmax"]), float(d["ymin"]), float(d["ymax"])


def validate(doc) -> None:
    if doc.si is None:
        _refuse(f'{FRACTURE} reads format 0.3 only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    from .geometry import dropped_features
    from .mechanics_regions import _boundary_names
    from .thermal_regions import SIDES, boundary_names, exterior_sides, handoff_03, mesh_controls_03, \
        region_mesh_settings_03
    name, p, path = _entry(doc)
    if not doc.is_version_1:
        _refuse(f"geometry: {FRACTURE} takes a version 1 geometry block with one 2d component", "geometry")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    region_mesh_settings_03(doc, f"a {FRACTURE} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        _refuse(f"{where}.background.material: {FRACTURE} needs a background material (the body); a hole is a void "
                "feature", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped) + f" A {FRACTURE} document refuses a feature that contributes nothing.",
                f"{where}.features")
    mesh_controls_03(doc, h)
    materials = doc.si.get("materials") or {}
    used = list(dict.fromkeys(m for m in [h.background.get("material")] + [r["material"] for r in h.regions()]
                              if m is not None))
    if len(used) != 1:
        _refuse(f"materials: {FRACTURE} takes one material for the whole body (the engine's constants are scalars); "
                f"the component uses {used}", "materials")
    mname = used[0]
    if mname not in materials:
        _refuse(f"{where}: material {mname!r} is not a name of materials", "materials", "E-MATERIAL-UNKNOWN")
    record = materials[mname]
    for key in MATERIAL_KEYS:
        if key not in record:
            _refuse(f"materials.{mname}.{key}: {FRACTURE} needs {key} (no default)", f"materials.{mname}.{key}",
                    "E-KEY-MISSING")
    if not float(record["youngs_modulus"]) > 0:
        _refuse("youngs_modulus: expected a positive modulus", f"materials.{mname}.youngs_modulus", "E-DOMAIN")
    if not -1 < float(record["poisson_ratio"]) < 0.5:
        _refuse("poisson_ratio: must lie in (-1, 0.5)", f"materials.{mname}.poisson_ratio", "E-DOMAIN")
    if not float(record["critical_energy_release_rate"]) > 0:
        _refuse("critical_energy_release_rate: must be > 0", f"materials.{mname}.critical_energy_release_rate",
                "E-DOMAIN")
    if p["plane"] == "stress" and p["split"] != "none":
        _refuse(f"{path}.split: plane stress takes split \"none\" only (the out-of-plane strain of a split "
                "plane-stress state is an unknown of the split itself)", f"{path}.split")
    if not float(p["length_scale"]) > 0:
        _refuse("length_scale: must be > 0", f"{path}.length_scale", "E-DOMAIN")
    factors = p["load_factors"]
    if not 1 <= len(factors) <= MAXIMUM_LOAD_FACTORS:
        _refuse(f"{path}.load_factors: give 1 to {MAXIMUM_LOAD_FACTORS} load factors ({len(factors)} given)",
                f"{path}.load_factors", "E-DOMAIN")
    if not all(np.isfinite(float(v)) for v in factors):
        _refuse("load_factors: every load factor is finite", f"{path}.load_factors", "E-DOMAIN")
    opts = options(p)
    if not 0 <= opts["residual_stiffness"] <= 1e-2:
        _refuse("residual_stiffness: must lie in [0, 0.01]", f"{path}.residual_stiffness", "E-DOMAIN")
    for key in ("damage_tolerance", "energy_tolerance"):
        if not opts[key] > 0:
            _refuse(f"{key}: must be > 0", f"{path}.{key}", "E-DOMAIN")
    if not opts["staggered_iteration_limit"] >= 1:
        _refuse("staggered_iteration_limit: at least 1", f"{path}.staggered_iteration_limit", "E-DOMAIN")
    # boundary data: the names of mechanics.elasticity2d regions
    tags, outside, inside = boundary_names(h)
    sides = exterior_sides(h)[1]
    allowed = set(SIDES) | tags | outside
    for key in ("prescribed_displacement", "traction"):
        _boundary_names(p.get(key, {}), allowed, inside, f"{path}.{key}")
    displacement = p["prescribed_displacement"]
    for tag, components in displacement.items():
        if not components:
            _refuse(f"{path}.prescribed_displacement.{tag}: expected x and/or y",
                    f"{path}.prescribed_displacement.{tag}", "E-KEY-MISSING")
    held = {c for components in displacement.values() for c in components}
    if held != set(COMPONENTS):
        _refuse(f"{path}.prescribed_displacement: constraints leave a rigid-body motion free; fix x and y somewhere, "
                f"and block rotation{CLAMPS}", f"{path}.prescribed_displacement")
    for tag, vector in (p.get("traction") or {}).items():
        if len(vector) != 2:
            _refuse(f"{path}.traction.{tag}: traction is a global [x, y] vector of two entries",
                    f"{path}.traction.{tag}", "E-VALUE-FORM")
        for i, c in enumerate(COMPONENTS):
            if c in displacement.get(tag, {}) and float(vector[i]) != 0:
                _refuse(f"{path}.traction.{tag}: nonzero {c} traction on a boundary whose {c} displacement is "
                        "prescribed", f"{path}.traction.{tag}")
    from .mechanics import default_traction_free_03
    default_traction_free_03(doc, name, p, sides, h)
    # initial cracks: straight segments inside the closed domain (their mesh checks come after meshing)
    cracks = p.get("initial_cracks") or []
    if len(cracks) > MAXIMUM_CRACKS:
        _refuse(f"{path}.initial_cracks: at most {MAXIMUM_CRACKS} segments ({len(cracks)} given)",
                f"{path}.initial_cracks", "E-DOMAIN")
    xmin, xmax, ymin, ymax = _domain_box(doc)
    size = max(xmax - xmin, ymax - ymin)
    for i, crack in enumerate(cracks):
        at = f"{path}.initial_cracks[{i}]"
        extra = sorted(set(crack) - {"from", "to"})
        if extra:
            _refuse(f"{at}.{extra[0]}: a crack segment takes from and to", f"{at}.{extra[0]}", "E-KEY-UNKNOWN")
        for key in ("from", "to"):
            point = crack[key]
            if len(point) != 2:
                _refuse(f"{at}.{key}: give the position [x, y]", f"{at}.{key}", "E-VALUE-FORM")
            x, y = (float(v) for v in point)
            tol = CRACK_TOLERANCE * size
            if not (xmin - tol <= x <= xmax + tol and ymin - tol <= y <= ymax + tol):
                _refuse(f"{at}.{key}: the point lies outside the component's domain", f"{at}.{key}", "E-DOMAIN")
        a, b = np.asarray(crack["from"], dtype=float), np.asarray(crack["to"], dtype=float)
        if not np.linalg.norm(b - a) > CRACK_TOLERANCE * size:
            _refuse(f"{at}: from and to are the same point; a crack has a length", at, "E-DOMAIN")
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {FRACTURE} takes {{"type": "single"}} (the load path is load_factors)', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {FRACTURE} is headless; set results.plots to false", "results.plots")


# ----------------------------------------------------------------------------- initial cracks on the mesh

def _clip(a, b, corners):
    """``(t0, t1)`` (T,) of the segment a + t (b - a), t in [0, 1], clipped to each closed triangle (empty where
    t0 > t1)."""
    d = b - a
    t0 = np.zeros(len(corners))
    t1 = np.ones(len(corners))
    u, v = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
    sign = np.sign(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    scale = np.linalg.norm(d)
    for k in range(3):
        p, q = corners[:, k], corners[:, (k + 1) % 3]
        e = q - p
        length = np.linalg.norm(e, axis=1)
        n = sign[:, None] * np.column_stack([-e[:, 1], e[:, 0]]) / length[:, None]   # inward unit normal
        # inside: n . (a + t d - p) >= -tol
        num = -(np.einsum("ij,ij->i", n, a - p)) - CRACK_TOLERANCE * scale
        den = n @ d
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = num / den
        enter = den > 0
        leave = den < 0
        t0 = np.where(enter, np.maximum(t0, ratio), t0)
        t1 = np.where(leave, np.minimum(t1, ratio), t1)
        outside = (den == 0) & (num > 0)
        t1 = np.where(outside, -1.0, t1)
    return t0, t1


def _on_boundary(point, nodes, border_edges, outer):
    """Whether ``point`` lies on an edge of the body's boundary (not a region boundary inside it)."""
    edges = border_edges[outer]
    if not len(edges):
        return False
    p, q = nodes[edges[:, 0]], nodes[edges[:, 1]]
    d = q - p
    t = np.clip(np.einsum("ij,ij->i", point - p, d) / np.einsum("ij,ij->i", d, d), 0.0, 1.0)
    gap = np.linalg.norm(point - (p + t[:, None] * d), axis=1)
    scale = float(np.ptp(nodes, axis=0).max())
    return bool(gap.min() <= 1e-9 * scale)


def _segment_distance(points, a, b):
    d = b - a
    t = np.clip(((points - a) @ d) / (d @ d), 0.0, 1.0)
    return np.linalg.norm(points - (a + t[:, None] * d), axis=1)


def _on_edges(a, b, nodes, edges):
    """Edges (E, 2) the segment overlaps along a positive length (collinear within the tolerance)."""
    d = b - a
    length = np.linalg.norm(d)
    unit = d / length
    normal = np.array([-unit[1], unit[0]])
    p, q = nodes[edges[:, 0]], nodes[edges[:, 1]]
    tol = CRACK_TOLERANCE * length
    collinear = (np.abs((p - a) @ normal) <= tol) & (np.abs((q - a) @ normal) <= tol)
    s0, s1 = (p - a) @ unit, (q - a) @ unit
    lo, hi = np.maximum(np.minimum(s0, s1), 0.0), np.minimum(np.maximum(s0, s1), length)
    return collinear & (hi - lo > tol)


def crack_hold(doc, mesh):
    """``({node: 1.0}, [per crack: {"hold_radius", "held_nodes", "crossed_triangles", "inner_ends_moved"}])``: the
    damage the initial
    cracks hold. A segment that leaves the meshed body (crosses a void or the outside) or lies along a region
    boundary or the body's boundary is refused (E-DOMAIN), by name."""
    name, p, path = _entry(doc)
    cracks = p.get("initial_cracks") or []
    nodes = np.asarray(mesh.nodes, dtype=float)
    tri = np.asarray(mesh.triangles, dtype=int)
    corners = nodes[tri]
    longest = np.max(np.linalg.norm(corners - np.roll(corners, -1, axis=1), axis=2), axis=1)
    regions = np.asarray(mesh.regions) if mesh.regions is not None else np.zeros(len(tri), dtype=int)
    # the region boundaries: edges with one triangle (the body's boundary) or two of different regions
    pairs = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    owner = np.tile(np.arange(len(tri)), 3)
    unique, inverse, counts = np.unique(pairs, axis=0, return_inverse=True, return_counts=True)
    inverse = inverse.ravel()
    first = np.full(len(unique), -1)
    second = np.full(len(unique), -1)
    for k, e in enumerate(inverse):
        if first[e] < 0:
            first[e] = owner[k]
        else:
            second[e] = owner[k]
    boundary = (counts == 1) | ((second >= 0) & (regions[first] != regions[np.maximum(second, 0)]))
    border_edges = unique[boundary]
    counts_boundary = (counts == 1)[boundary]           # of those, the body's own boundary
    held, report = {}, []
    for i, crack in enumerate(cracks):
        at = f"{path}.initial_cracks[{i}]"
        a, b = np.asarray(crack["from"], dtype=float), np.asarray(crack["to"], dtype=float)
        t0, t1 = _clip(a, b, corners)
        hit = t1 - t0 > CRACK_TOLERANCE
        spans = sorted(zip(t0[hit], t1[hit]))
        reach = 0.0
        for s, e in spans:
            if s > reach + CRACK_TOLERANCE:
                break
            reach = max(reach, e)
        if not spans or spans[0][0] > CRACK_TOLERANCE or reach < 1.0 - CRACK_TOLERANCE:
            gap = a + min(max(reach, 0.0), 1.0) * (b - a)
            _refuse(f"{at}: the segment leaves the meshed body near ({gap[0]:.6g} m, {gap[1]:.6g} m) (it crosses a "
                    "void feature or runs outside the component); a crack lies in the material, its ends may touch "
                    "the boundary", at, "E-DOMAIN")
        along = _on_edges(a, b, nodes, border_edges)
        if along.any():
            e = border_edges[np.flatnonzero(along)[0]]
            _refuse(f"{at}: the segment runs along a region boundary or the body's boundary (the mesh edge from "
                    f"({nodes[e[0], 0]:.6g} m, {nodes[e[0], 1]:.6g} m) to ({nodes[e[1], 0]:.6g} m, "
                    f"{nodes[e[1], 1]:.6g} m)); a crack lies inside one region", at, "E-DOMAIN")
        radius = float(longest[hit].max())
        # the hold reaches one radius past an end inside the body, so the held crack would be longer than written by
        # that radius (7 % of the reaction on the shipped example on a 0.045 mm mesh): each inner end is moved in by
        # the radius; an end on the body's boundary stays
        length = float(np.linalg.norm(b - a))
        direction = (b - a) / length
        # an end that lies on another initial crack (its end or its line: a joint, a T or an X) is not an end of the
        # crack, so it stays too
        others = [(np.asarray(c["from"], dtype=float), np.asarray(c["to"], dtype=float))
                  for j, c in enumerate(cracks) if j != i]
        scale = float(np.ptp(nodes, axis=0).max())
        inner = [not _on_boundary(end, nodes, border_edges, counts_boundary)
                 and not any(float(_segment_distance(end[None, :], p, q)[0]) <= 1e-9 * scale for p, q in others)
                 for end in (a, b)]
        cut = radius * (inner[0] + inner[1])
        if cut >= length:
            _refuse(f"{at}: the crack ({length:.6g} m) is not longer than {cut:.6g} m, its hold radius "
                    f"{radius:.6g} m at each of its {inner[0] + inner[1]} end(s) inside the body (each such end is "
                    "moved in by the radius); refine the mesh along it (the radius is the longest edge of the "
                    "triangles it crosses)", at, "E-DOMAIN")
        a_held = a + (radius * direction if inner[0] else 0.0)
        b_held = b - (radius * direction if inner[1] else 0.0)
        close = np.flatnonzero(_segment_distance(nodes, a_held, b_held) <= radius * (1 + 1e-12))
        for n in close:
            held[int(n)] = 1.0
        report.append({"hold_radius": radius, "held_nodes": int(len(close)),
                       "crossed_triangles": int(np.count_nonzero(hit)),
                       "inner_ends_moved": int(inner[0] + inner[1])})
    return dict(sorted(held.items())), report


# ----------------------------------------------------------------------------- the solve

def build_mesh(doc):
    """``(mesh in metres, {region: material}, seconds)`` of a validated document."""
    return common.mesh(doc)


def fracture2d_mesh(doc):
    """``(mesh, {region: material})`` of a document: the mesh ``run`` solves on."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    mesh, region_materials, _seconds = build_mesh(doc)
    return mesh, region_materials


def _check_size(doc, mesh):
    name, p, path = _entry(doc)
    triangles = len(mesh.triangles)
    if triangles > MAXIMUM_TRIANGLES:
        _refuse(f"mesh: {triangles} triangles; {FRACTURE} solves at most {MAXIMUM_TRIANGLES} (coarsen "
                "mesh.element_size away from the crack path)", "mesh.element_size", "E-DOMAIN")
    steps = len(p["load_factors"])
    need = steps * 5 * len(mesh.nodes) * 8
    if need > MAXIMUM_HISTORY_BYTES:
        _refuse(f"{path}.load_factors: {steps} load factors on {len(mesh.nodes)} nodes keep {need / 1e6:.1f} MB of "
                f"per-step damage, displacement and reaction; at most {MAXIMUM_HISTORY_BYTES / 1e6:.0f} MB (fewer load "
                "factors or a coarser mesh)", f"{path}.load_factors", "E-DOMAIN")


def solver_arguments(doc, mesh, region_materials) -> dict:
    """The keyword arguments of the engine call (SI), with the boundary data of mechanics.elasticity2d regions."""
    from .mechanics_regions import region_mechanics_inputs
    name, p, path = _entry(doc)
    inputs = region_mechanics_inputs(doc, mesh, region_materials)
    (material,) = set(region_materials.values())
    record = doc.si["materials"][material]
    held, _report = crack_hold(doc, mesh)
    out = {"youngs_modulus": float(record["youngs_modulus"]), "poisson_ratio": float(record["poisson_ratio"]),
           "plane": p["plane"], "critical_energy_release_rate": float(record["critical_energy_release_rate"]),
           "length_scale": float(p["length_scale"]), "prescribed_displacement": inputs["prescribed_displacement"],
           "load_factors": load_factors(p), "model": p["crack_density"], "split": p["split"],
           "traction": inputs["traction"], "prescribed_damage": held or None, **options(p)}
    return out


def _warn(doc, found):
    """Append the warning ``found``, acknowledged when ``physics.<n>.accept`` gives a reason for its code."""
    from .diagnostics import acknowledge
    name, _p, _path = _entry(doc)
    reason = (((doc.data.get("physics") or {}).get(name, {}).get("accept")) or {}).get(found.code)
    doc.diagnostics.append(found if reason is None else acknowledge(found, reason))


def _resolution_before(doc, mesh, ell):
    from physmat.units import Diagnostic
    nodes = np.asarray(mesh.nodes, dtype=float)
    corners = nodes[np.asarray(mesh.triangles)]
    longest = float(np.max(np.linalg.norm(corners - np.roll(corners, -1, axis=1), axis=2)))
    if longest > RESOLUTION_LIMIT * ell:
        found = Diagnostic("W-RESOLUTION", "mesh", f"the longest triangle edge is {longest / ell:.3g} length_scale "
                           f"(above {RESOLUTION_LIMIT:g}): the damage band is resolved only where the triangles are at "
                           "most length_scale / 2; refine the mesh wherever a crack may run")
        _warn(doc, found)


def _resolution_after(doc, solid, caught=()):
    """One W-RESOLUTION at the load factors for the steps that leave coarse damaged triangles and for those whose
    largest damage driving forces lie in coarse triangles (the engine's PhaseFieldResolutionWarning)."""
    from galerkin.phase_field_fracture2d import PhaseFieldResolutionWarning
    from physmat.units import Diagnostic
    _name, _p, path = _entry(doc)
    steps = [k for k, r in enumerate(np.asarray(solid.resolution, dtype=float)) if r > RESOLUTION_LIMIT]
    tip = sorted({int(k) for w in caught if isinstance(w.message, PhaseFieldResolutionWarning)
                  and "driving force" in str(w.message) for k in getattr(w.message, "step_indices", ())})
    parts = []
    if steps:
        worst = float(np.max(solid.resolution))
        parts.append(f"load steps {steps} leave damaged triangles (damage >= 0.5 at a node) longer than "
                     f"{RESOLUTION_LIMIT:g} length_scale (largest {worst:.3g}); refine the mesh where the crack runs")
    if tip:
        parts.append(f"at load steps {tip} the triangles with the largest damage driving force are longer than "
                     f"{RESOLUTION_LIMIT:g} length_scale, so a crack starting there carries a larger load than on a "
                     "fine mesh; refine the mesh where the crack starts")
    if parts:
        _warn(doc, Diagnostic("W-RESOLUTION", f"{path}.load_factors", "; ".join(parts)))


def _engine_warnings(doc, caught):
    """The engine's other warnings as document diagnostics: the length scale (W-LENGTH-SCALE) and the load steps in
    which the crack jumped (W-LOAD-STEP, one for all steps); any other warning is passed on unchanged."""
    from galerkin.phase_field_fracture2d import (PhaseFieldBandLockingWarning, PhaseFieldCrackClosureWarning,
                                                 PhaseFieldLoadStepWarning, PhaseFieldResolutionWarning)
    from physmat.units import Diagnostic
    _name, _p, path = _entry(doc)
    seen = set()
    jumps = sorted({int(k) for w in caught if isinstance(w.message, PhaseFieldLoadStepWarning)
                    for k in w.message.step_indices})
    if jumps:
        first = next(str(w.message) for w in caught if isinstance(w.message, PhaseFieldLoadStepWarning))
        _warn(doc, Diagnostic("W-LOAD-STEP", f"{path}.load_factors", (
            f"at load steps {jumps} the crack grew by more than {2:g} length_scale in one step while the load rose "
            f"by more than 10 %; the crack path and length then depend on the load step: add load factors there "
            f"(first: {first})")))
    closing = [w.message for w in caught if isinstance(w.message, PhaseFieldCrackClosureWarning)]
    if closing:
        steps = sorted({int(i) for w in closing for i in w.step_indices})
        _warn(doc, Diagnostic("W-CRACK-CLOSING", f"{path}.split", (
            f"at load steps {steps} a crack is pressed shut or sheared and the split drops part of its contact; where "
            f"it is pressed shut the reaction there is too low, while a band that slides can also trip this check and "
            f"the reaction may then be right ({closing[0]})")))
    locking = [w.message for w in caught if isinstance(w.message, PhaseFieldBandLockingWarning)]
    if locking:
        steps = sorted({int(i) for w in locking for i in w.step_indices})
        _warn(doc, Diagnostic("W-BAND-LOCKING", f"{path}.split", (
            f"at load steps {steps} the broken band carries a traction a frictionless crack cannot (it slides, or it "
            f"is open); the reaction there is too large ({locking[0]})")))
    for w in caught:
        if isinstance(w.message, (PhaseFieldResolutionWarning, PhaseFieldLoadStepWarning,
                                  PhaseFieldCrackClosureWarning, PhaseFieldBandLockingWarning)):
            continue
        text = str(w.message)
        if not (isinstance(w.message, UserWarning) and text.startswith("length_scale")):
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)        # not ours: pass it on
            continue
        if text in seen:
            continue
        seen.add(text)
        _warn(doc, Diagnostic("W-LENGTH-SCALE", f"{path}.length_scale", text))


def steps_with_a_run(result) -> list:
    """The steps in which the crack broke a node far from all that was broken before."""
    from scipy.spatial import cKDTree
    nodes, reach = np.asarray(result.mesh.nodes, dtype=float), RUN_LENGTHS * result.solver_arguments["length_scale"]
    before, steps = result.initial_damage() >= BROKEN, []
    for k, damage in enumerate(np.asarray(result.solid.damage_history, dtype=float)):
        broken = damage >= BROKEN
        new = broken & ~before
        if new.any() and (not before.any() or cKDTree(nodes[before]).query(nodes[new])[0].max() > reach):
            steps.append(k)
        before |= broken
    return steps


def _reaction_curves(result) -> dict:
    """{(boundary, component): (K,) |reaction|} of every prescribed boundary."""
    return {(tag, c): np.abs(total[:, c]) for tag, total in result.reaction_by_boundary().items() for c in range(2)}


def _unbroken_reactions(result, factor):
    """``_reaction_curves`` at ``factor`` of the body as the initial cracks leave it, one value each: a step so small that nothing
    breaks, scaled; None when that step does not converge."""
    import copy

    from galerkin.phase_field_fracture2d import PhaseFieldConvergenceError
    small = copy.copy(result)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")                        # the run itself has told them
        try:
            small.solid = engine()(result.mesh, **dict(result.solver_arguments, load_factors=[SMALL_STEP * factor]))
        except PhaseFieldConvergenceError:
            return None
    return {key: float(curve[0]) / SMALL_STEP for key, curve in _reaction_curves(small).items()}


def missed_peak(result):
    """``(boundary, component, largest stored |reaction|, [(factor before, factor after), ...], bound or None)``: the steps in which
    the crack ran, or a reaction over the load factor fell by ``STIFFNESS_DROP``, and a reaction may have passed the largest stored
    one of all boundaries and components; and the bound of all of them on the whole path. None without such a step.

    Damage never heals, so the work of the prescribed displacements over the squared load factor never grows, and with one
    displacement in one direction neither does its reaction over the load factor (with several the reactions share the work, and
    this is an estimate, tested on random plates): on the way to factor b it stays below its last stored
    value times b over that value's factor. A crack that closes makes the body stiffer, so that value has to be of the same sign of
    the factor; without one a step in which something broke takes the reactions of the unbroken body (one more small step solved).
    Where a traction acts as well, or that small step does not converge, nothing bounds the reactions."""
    p = _entry(result.doc)[1]
    if not any(value for components in p["prescribed_displacement"].values() for value in components.values()):
        return None                                            # the tractions set the reactions, whatever the crack does
    curves = _reaction_curves(result)
    (tag, c), curve = max(curves.items(), key=lambda item: item[1].max(initial=0.0))
    factors, top, steps = np.asarray(result.solid.load_factor, dtype=float), float(curve.max(initial=0.0)), []
    ran, limit = set(steps_with_a_run(result)), top
    if any(np.any(t) for t in (p.get("traction") or {}).values()):
        limit = np.inf
    broken = np.vstack([result.initial_damage(), result.solid.damage_history]) >= BROKEN
    for k, factor in enumerate(factors):
        before = np.flatnonzero(factors[:k] * factor > 0)
        if len(before):
            straight = {key: float(v[before[-1]] * factor / factors[before[-1]]) for key, v in curves.items()}
        elif factor and np.any(broken[k + 1] & ~broken[:k + 1].any(axis=0)):
            straight = _unbroken_reactions(result, factor) or dict.fromkeys(curves, np.inf)
        else:
            continue
        limit = max(limit, *straight.values())
        if any(most > (1 + PEAK_TOLERANCE) * top and (k in ran or curves[key][k] < (1 - STIFFNESS_DROP) * most)
               for key, most in straight.items()):
            steps.append((float(factors[k - 1]) if k else 0.0, float(factor)))
    return (tag, COMPONENTS[c], top, steps, limit if np.isfinite(limit) else None) if steps else None


def _note_runs(result):
    """``I-CRACK-RUN`` when the crack grew between two load factors and the peak of the reaction there is not stored."""
    from physmat.units import Diagnostic
    found = missed_peak(result)
    if found is None:
        return
    tag, component, top, runs, bound = found
    between = ", ".join(f"{a:.6g} and {b:.6g}" for a, b in runs[:3]) + (f" and {len(runs) - 3} more" if len(runs) > 3 else "")
    limit = "nothing bounds it here" if bound is None else f"the stiffness before the growth gives at most {bound:.4g} N/m for any boundary"
    result.doc.diagnostics.append(Diagnostic(
        "I-CRACK-RUN", f"{_entry(result.doc)[2]}.load_factors",
        f"the crack grew between the load factors {between}. The reaction rose on the way to a value that is not stored, so the peak may lie above "
        f"the largest stored reaction, {top:.4g} N/m in {component} on '{tag}'; {limit}. For the peak and the load at which the crack grows, "
        "add load factors between them"))


def engine():
    from galerkin.phase_field_fracture2d import solve_phase_field_fracture_2d
    return solve_phase_field_fracture_2d


def solve(doc, mesh, region_materials):
    """``(engine result, keyword arguments, stopped)`` for a validated document on its mesh; ``stopped`` is None or
    ``(reached factor, target factor, reason)`` with the result of the converged steps."""
    from galerkin.phase_field_fracture2d import PhaseFieldConvergenceError
    name, p, path = _entry(doc)
    _check_size(doc, mesh)
    kwargs = solver_arguments(doc, mesh, region_materials)
    _resolution_before(doc, mesh, kwargs["length_scale"])
    stopped = None

    caught = []

    def call(arguments):
        with warnings.catch_warnings(record=True) as found:
            warnings.simplefilter("always")
            try:
                return engine()(mesh, **arguments)
            finally:                    # kept also when the engine stops: its warnings come with the error
                caught[:] = found
    try:
        solid = call(kwargs)
    except PhaseFieldConvergenceError as exc:
        k = int(exc.step_index)
        factors = kwargs["load_factors"]
        reason = f"step {k}: {exc}; {stop_advice(str(exc))}"
        if k == 0:
            _engine_warnings(doc, caught)
            _refuse(f"{path}.load_factors: the path stopped at its first load factor ({reason}); nothing converged, so "
                    "nothing is kept", f"{path}.load_factors", "E-PATH-STOPPED")
        # the converged steps again: the same arithmetic, so the same arrays
        solid = call(dict(kwargs, load_factors=factors[:k]))
        stopped = (float(factors[k - 1]), float(factors[k]), reason)
    except ValueError as exc:
        text = str(exc)
        if text.startswith("mesh: too coarse"):
            _refuse(f"{path}.length_scale: {text}", f"{path}.length_scale", "E-DOMAIN")
        raise DocumentError(f"{path}: {text}", path=path, code="E-CONTRACT") from exc
    for key in ("displacement_history", "damage_history", "reaction_force_per_depth_history", "stress"):
        if not np.isfinite(np.asarray(getattr(solid, key), dtype=float)).all():
            _refuse(f"{path}: the phase-field solve is not finite; check the material constants and the loads", path,
                    "E-DOMAIN")
    _resolution_after(doc, solid, caught)
    _engine_warnings(doc, caught)
    return solid, kwargs, stopped


def run(doc, verbose=True):
    doc.validate()
    mesh, region_materials, mesh_seconds = build_mesh(doc)
    start = time.perf_counter()
    solid, kwargs, stopped = solve(doc, mesh, region_materials)
    result = FractureRunResult(doc, mesh, region_materials, kwargs, solid,
                               {"mesh": mesh_seconds, "solve": time.perf_counter() - start}, stopped)
    _note_runs(result)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    if stopped is not None:
        from .mechanics_nonlinear3d import _stop
        _name, _p, path = _entry(doc)
        _stop(doc, result, path, stopped[0], stopped[1], stopped[2])
    return result


# ----------------------------------------------------------------------------- results

class FractureRunResult:
    """A ``mechanics.phase_field_fracture2d`` result in SI, per metre of depth: ``solid`` is galerkin's
    ``PhaseFieldFracture2DResult`` (of the converged steps when the path stopped); row k of every per-step array is
    load factor k."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def __init__(self, doc, mesh, region_materials, solver_arguments, solid, timings, stopped=None):
        self.doc = doc
        self.mesh = mesh
        self.region_materials = region_materials
        self.solver_arguments = solver_arguments
        self.solid = solid
        self.timings = timings
        self.stopped = stopped
        self.log = []

    save = m3._SolidResult.save

    @property
    def complete(self) -> bool:
        return self.stopped is None

    @property
    def displacement(self):
        return np.asarray(self.solid.displacement, dtype=float)

    @property
    def damage(self):
        return np.asarray(self.solid.damage, dtype=float)

    @property
    def load_factor(self):
        return np.asarray(self.solid.load_factor, dtype=float)

    def held_nodes(self):
        held = self.solver_arguments.get("prescribed_damage") or {}
        return np.array(sorted(held), dtype=np.int64)

    def initial_damage(self):
        """(N,): the damage the path starts from, 1 on the held nodes and 0 elsewhere."""
        d = np.zeros(len(self.mesh.nodes))
        d[self.held_nodes()] = 1.0
        return d

    def arrays(self) -> dict:
        s = self.solid
        stress = np.asarray(s.stress, dtype=float)
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
                "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "load_factor": np.asarray(s.load_factor, dtype=float),
                "displacement": np.asarray(s.displacement_history, dtype=float),
                "damage": np.asarray(s.damage_history, dtype=float),
                "reaction_force_per_depth": np.asarray(s.reaction_force_per_depth_history, dtype=float),
                "stress": np.column_stack([stress[:, 0, 0], stress[:, 1, 1], stress[:, 0, 1]]),
                "initial_damage": self.initial_damage()}

    def _owners(self):
        """{name: [(node, component), ...]}: the prescribed (node, component) pairs each name holds first."""
        _name, p, _path = _entry(self.doc)
        seen, out = set(), {}
        for tag, components in p["prescribed_displacement"].items():
            pairs = []
            for c in components:
                comp = COMPONENTS.index(c)
                for node in np.asarray(self.mesh.boundary[tag], dtype=int):
                    key = (int(node), comp)
                    if key not in seen:
                        seen.add(key)
                        pairs.append(key)
            out[tag] = pairs
        return out

    def reaction_by_boundary(self) -> dict:
        """{name: (K, 2)} N/m: the reaction each prescribed boundary exerts at every step."""
        r = np.asarray(self.solid.reaction_force_per_depth_history, dtype=float)
        out = {}
        for tag, pairs in self._owners().items():
            total = np.zeros((len(r), 2))
            for node, comp in pairs:
                total[:, comp] += r[:, node, comp]
            out[tag] = total
        return out

    def result_lines(self) -> list:
        s = self.solid
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles (P1); "
                 f"{s.model}, split {s.split}, plane {s.plane}; {len(s.load_factor)} load steps"]
        for k, factor in enumerate(np.asarray(s.load_factor)):
            lines.append(f"step {k}: load factor {float(factor):.8g}, {int(s.staggered_iterations[k])} staggered "
                         f"iterations, largest damage {float(np.max(s.damage_history[k])):.6g}, strain energy "
                         f"{float(s.strain_energy_per_depth[k]):.8g} J/m, fracture energy "
                         f"{float(s.fracture_energy_per_depth[k]):.8g} J/m")
        if self.stopped is not None:
            lines.append(f"stopped at load factor {self.stopped[0]:.12g} (target {self.stopped[1]:.12g}): "
                         f"{self.stopped[2]}")
        return lines

    def summary(self) -> dict:
        vo, ta = results_common.value_object, results_common.tagged_array
        from .thermal_regions import depth_03
        doc, s = self.doc, self.solid
        name, p, _path = _entry(doc)
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "time_axis": FIELDS[k][2],
                      "shape": list(a.shape), "components": FIELDS[k][3]} for k, a in arrays.items()}
        names = list(self.mesh.region_names)
        regions = np.asarray(self.mesh.regions)
        depth = depth_03(doc)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": FRACTURE,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(fields),
               "coordinate_system": "cartesian", "plane": p["plane"], "crack_density": p["crack_density"],
               "split": p["split"], "length_scale": vo(float(p["length_scale"]), "length_scale"),
               **{key: self.solver_arguments[key] for key in DEFAULTS},
               "region_names": names,
               "regions": {r: {"material": self.region_materials[r], "triangles": int(np.sum(regions == i))}
                           for i, r in enumerate(names)},
               "materials": results_common.material_summary(doc.si["materials"]),
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "reaction_sign": REACTION_SIGN,
               "other_boundaries": "traction-free",
               "complete": self.complete}
        if not self.complete:
            reached, target, reason = self.stopped
            out["stopped"] = {"at_load_factor": vo(reached, "load_factor"), "target": vo(target, "load_factor"),
                              "reason": reason}
        _held, report = crack_hold(doc, self.mesh)
        out["initial_cracks"] = [{"from": ta(c["from"], "position"), "to": ta(c["to"], "position"),
                                  "hold_radius": vo(r["hold_radius"], "length"), "held_nodes": r["held_nodes"],
                                  "crossed_triangles": r["crossed_triangles"],
                                  "inner_ends_moved": r["inner_ends_moved"]}
                                 for c, r in zip(p.get("initial_cracks") or [], report)]
        out["held_damage_nodes"] = int(len(self.held_nodes()))
        out["load_factors"] = load_factors(p)
        by_name = self.reaction_by_boundary()
        steps = []
        for k, factor in enumerate(np.asarray(s.load_factor, dtype=float)):
            step = {"load_factor": vo(float(factor), "load_factor"),
                    "staggered_iterations": int(s.staggered_iterations[k]),
                    "last_damage_change": float(s.staggered_damage_change[k]),
                    "maximum_damage": float(np.max(s.damage_history[k], initial=0.0)),
                    "reaction_force_per_depth": {t: ta(v[k], "reaction_force_per_depth") for t, v in by_name.items()},
                    "strain_energy_per_depth": vo(float(s.strain_energy_per_depth[k]), "strain_energy_per_depth"),
                    "fracture_energy_per_depth": vo(float(s.fracture_energy_per_depth[k]),
                                                    "fracture_energy_per_depth"),
                    "external_work_per_depth": vo(float(s.external_work_per_depth[k]), "external_work_per_depth")}
            if depth is not None:
                step["reaction_force"] = {t: ta(v[k] * depth, "reaction_force") for t, v in by_name.items()}
            results_common.add_depth_totals(step, depth)
            steps.append(step)
        out["steps"] = steps
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = _entry(doc)
    parts = [f"prescribed_displacement on {', '.join(p['prescribed_displacement'])}"]
    if p.get("traction"):
        parts.append("traction on " + ", ".join(p["traction"]))
    cracks = p.get("initial_cracks") or []
    lines = [f"{doc.si['name']} (openphysics 0.3)",
             f"  physics {name}: {FRACTURE}, quasi-static phase-field brittle fracture, {p['crack_density']}, split "
             f"{p['split']}, plane {p['plane']}, per metre of depth",
             f"  length_scale {shown(doc, f'{path}.length_scale')}; {len(p['load_factors'])} load factors; "
             f"{len(cracks)} initial crack{'s' if len(cracks) != 1 else ''}",
             f"  {'; '.join(parts)}; other boundaries traction-free",
             f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT}",
             f"  mesh: element_size {shown(doc, 'mesh.element_size')}"]
    return "\n".join(lines)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset(TYPES), precedence=73,
    validate=validate, run=run, summary=summary_text, result_types=(FractureRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a stage of phase-field fracture documents; use run(document)",
    slots=fracture_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
