# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.phase_field_fracture3d``: quasi-static phase-field brittle fracture of one ``3d`` component (headless).

Format 0.3 documents for ``galerkin.phase_field_fracture3d.solve_phase_field_fracture_3d``: one version 1 ``3d``
component (one material for the whole body), meshed by the routes of the 3D mechanics kinds (``simcase.mechanics3d``),
whose geometry, boundary names, ``supports`` ({boundary: "fixed" | "roller"}), ``prescribed_displacement``
({boundary: {"x"?, "y"?, "z"?: length}}) and ``traction`` rules this module calls, all multiplied by each of
``load_factors``. The names of the 2D kind ``mechanics.phase_field_fracture2d`` are kept wherever the meaning is the
same: ``crack_density`` AT1 or AT2, ``split``, ``length_scale``, ``critical_energy_release_rate`` in
``materials.<m>`` and the optional engine keys. ``initial_cracks`` are planar convex polygons: the damage is held at
1 on every node within the longest edge r of the tetrahedra a polygon crosses, each edge inside the body moved in by
r first (so the held crack is as large as written); the tetrahedra the held part crosses are broken.

Before the solve, once the mesh is known, the kind estimates the bytes of the saved ``fields.npz`` and of the
engine's in-memory histories (``I-PHASE-FIELD-STORAGE``, ``W-PHASE-FIELD-STORAGE`` above a quarter of
``maximum_saved_bytes``, ``E-PHASE-FIELD-STORAGE`` above it or above the engine's ``HISTORY_LIMIT_BYTES``) and the
run cost from the engine page's measured table (``I-PHASE-FIELD-COST``, ``W-PHASE-FIELD-COST`` above
``WARN_TETRAHEDRA`` tetrahedra or an onset step estimated above ``WARN_ONSET_SECONDS``). Every warning the engine
raises becomes a document diagnostic (``W-RESOLUTION``, ``W-LOAD-STEP``, ``W-CRACK-CLOSING``, ``W-BAND-LOCKING``,
``W-LENGTH-SCALE``, ``W-STRENGTH``, ``W-POISSON``, else ``W-PHASE-FIELD-ENGINE``); a step that does not converge is ``E-PATH-STOPPED`` with the converged steps kept
(``error.partial``). See docs/packages/simcase/mechanics_phase_field_fracture3d.md.
"""

from __future__ import annotations

import copy
import math
import re
import time
import warnings

import numpy as np

from . import mechanics3d as m3, mechanics_nonlinear3d as nl, thermal3d as t3
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

KIND_NAME = "phase_field_fracture3d"
FRACTURE = "mechanics.phase_field_fracture3d"
TYPES = (FRACTURE,)
RESULT_FORMAT = FRACTURE + "-result-v1"
FIELD_LAYOUT = "phase-field-fracture3d-p1-node-tet-regions-v1"
COMPONENTS = ("x", "y", "z")
MODELS = ("AT1", "AT2")
SPLITS = ("none", "volumetric-deviatoric", "spectral")
LINEAR_SOLVERS = ("auto", "direct", "amg-cg")
SAVE_HISTORY = ("damage", "all", "none")
MATERIAL_KEYS = ("youngs_modulus", "poisson_ratio", "critical_energy_release_rate")
#: the most load factors and initial cracks one document gives, and the vertices of one crack polygon
MAXIMUM_LOAD_FACTORS = 500
MAXIMUM_CRACKS = 20
POLYGON_VERTICES = (3, 16)
#: the most tetrahedra a document meshes to (checked after meshing, before the solve); the engine API itself takes
#: up to its MAX_TETS
MAXIMUM_TETRAHEDRA = 200_000
#: above this many tetrahedra (the engine page's practical size) the run warns (W-PHASE-FIELD-COST)
WARN_TETRAHEDRA = 50_000
#: a crack-onset step estimated above this many seconds warns (W-PHASE-FIELD-COST)
WARN_ONSET_SECONDS = 3600.0
#: the staggered iterations of a step below a crack's onset and of an onset step (the engine's default iteration
#: limit) that the cost estimate gives
BELOW_ONSET_ITERATIONS = 10
ONSET_ITERATIONS = 2000
#: the default of maximum_saved_bytes (fields.npz, uncompressed); above a quarter of it the run warns
DEFAULT_MAXIMUM_SAVED_BYTES = 1024 ** 3
STORAGE_WARNING_FRACTION = 0.25
#: the engine page's measured cost table ("Cost and practical size", one thread): (tetrahedra, seconds per
#: staggered iteration) of the direct and the AMG-CG displacement solves with split "none"; the time is interpolated
#: linearly in log-log between the two points of a solver and extended by that segment beyond them
COST_TABLE = {"direct": ((48_000, 10.1), (196_608, 178.8)), "amg-cg": ((196_608, 19.0), (511_104, 120.0))}
#: a split's time against "none": the table's spectral AMG-CG row at 196,608 tetrahedra over its "none" row (30.2 s
#: over 19.0 s), taken for both splits, whose stiffness the engine assembles at every Newton iteration ("none" scales
#: one stored stiffness by the degradation)
SPLIT_COST_FACTOR = 30.2 / 19.0
#: the peak memory of the table: (GB, at tetrahedra) in the direct and the AMG-CG range, scaled linearly
MEMORY_TABLE = {"direct": (0.8, 48_000), "amg-cg": (2.1, 196_608)}
#: below about this many tetrahedra the time per iteration is set by work the table does not measure, and the
#: estimate is a lower bound
SMALL_MESH_TETRAHEDRA = 10_000
SMALL_MESH_NOTE = ("on small meshes (below about 10,000 tetrahedra) the estimate is a lower bound: there the time per "
                   "iteration is set by work outside the linear solve, which the table does not measure")
#: the words every estimated time carries
MACHINE = "based on the machine that measured the engine's cost table"
#: largest longest-edge / length_scale ratio that resolves the damage band (the engine's RESOLUTION_LIMIT)
RESOLUTION_LIMIT = 0.5
#: the engine defaults the optional keys take (echoed in defaults_applied)
DEFAULTS = {"residual_stiffness": 1e-6, "damage_tolerance": 1e-4, "energy_tolerance": 1e-8,
            "staggered_iteration_limit": 2000}
#: a crack polygon within this fraction of its size of a plane counts as on it
CRACK_TOLERANCE = 1e-9
#: the summary bytes fields.npz keeps as metadata_json beside the arrays: a fixed part and one per load step and
#: per step and boundary name (an estimate; the arrays are counted exactly)
METADATA_BYTES = 16_384
METADATA_BYTES_PER_STEP = 600
METADATA_BYTES_PER_STEP_NAME = 250
REACTION_SIGN = ("reaction_force: force a support or a prescribed displacement exerts on the body, positive along "
                 "each axis; a (node, component) that two names hold is split between them by the consistent "
                 "boundary traction")
ADVICE = "raise staggered_iteration_limit or lower the load step"
#: the advice when the step stopped inside a subproblem rather than at the staggered iteration limit
SOLVER_ADVICE = ("the solver failed inside the step, not at staggered_iteration_limit, so raising that limit does "
                 "not help; report the document with this message")
#: the advice when the body separated under a traction
SEPARATION_ADVICE = "a traction cannot follow a crack through the body; prescribe a displacement on that boundary"
_T = ["xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"]
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None, None),
    "tetrahedron_regions": (None, "tetrahedra", None, None),
    "load_factor": ("load_factor", "load_steps", None, None),
    # at the end of the path
    "displacement": ("displacement", "nodes", None, ["x", "y", "z"]),
    "damage": ("damage", "nodes", None, None),
    "stress": ("stress", "tetrahedra", None, _T),
    # the damage the path starts from: 1 on the nodes the initial cracks hold, 0 elsewhere
    "initial_damage": ("initial_damage", "nodes", None, None),
    # at every converged load factor, as save_history asks
    "damage_history": ("damage", "load_steps_nodes", "load_factor", None),
    "displacement_history": ("displacement", "load_steps_nodes", "load_factor", ["x", "y", "z"]),
}


def stop_advice(reason):
    """ADVICE at the staggered iteration limit, SEPARATION_ADVICE when the body separated, SOLVER_ADVICE otherwise."""
    if "staggered iterations" in reason:
        return ADVICE
    return SEPARATION_ADVICE if "separated" in reason else SOLVER_ADVICE


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def fracture_slots():
    """The physics slots of ``mechanics.phase_field_fracture3d`` (``simcase.slots``), data only."""
    p = "physics.*{" + FRACTURE + "}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [FRACTURE], "required": True},
           {"pattern": f"{p}.crack_density", "kind": "enum", "values": list(MODELS), "required": True},
           {"pattern": f"{p}.split", "kind": "enum", "values": list(SPLITS), "required": True},
           q("length_scale", "length_scale", required=True),
           q("load_factors", "load_path_factor", ("SL", "TA"), required=True),
           obj("supports"), {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(m3.SUPPORT_KINDS)},
           obj("prescribed_displacement"),
           q("prescribed_displacement.*", "prescribed_displacement", ("CO",), components=list(COMPONENTS)),
           obj("traction"), q("traction.*", "traction", ("SL", "TA")),
           {"pattern": f"{p}.initial_cracks", "kind": "structural", "forms": ["LIST"]},
           obj("initial_cracks[]"),
           {"pattern": f"{p}.initial_cracks[].polygon", "kind": "structural", "forms": ["LIST"], "required": True},
           q("initial_cracks[].polygon[]", "position", ("SL",)),
           q("residual_stiffness", "residual_stiffness", ("BD",), default=DEFAULTS["residual_stiffness"],
             default_reason="the engine's residual stiffness k = 1e-6 (a broken element keeps k times its stiffness)"),
           q("damage_tolerance", "damage_tolerance", ("BD",), default=DEFAULTS["damage_tolerance"],
             default_reason="the 3D engine's stopping rule: largest nodal damage change 1e-4"),
           q("energy_tolerance", "energy_tolerance", ("BD",), default=DEFAULTS["energy_tolerance"],
             default_reason="the engine's stopping rule: relative energy decrease 1e-8"),
           q("staggered_iteration_limit", "staggered_iteration_limit", ("BC",),
             default=DEFAULTS["staggered_iteration_limit"],
             default_reason="the engine's limit of 2000 staggered iterations per load step"),
           {"pattern": f"{p}.linear_solver", "kind": "enum", "values": list(LINEAR_SOLVERS), "default": "auto",
            "default_reason": "the engine's choice: SuperLU up to 60,000 free displacement unknowns, AMG-CG above"},
           {"pattern": f"{p}.save_history", "kind": "enum", "values": list(SAVE_HISTORY), "default": "damage",
            "default_reason": "fields.npz keeps the damage of every load step (8 bytes per node and step)"},
           q("maximum_saved_bytes", "maximum_saved_bytes", ("BC",), default=DEFAULT_MAXIMUM_SAVED_BYTES,
             default_reason="1 GiB of fields.npz (uncompressed); a quarter of it warns")]
    for key in MATERIAL_KEYS:
        out.append(refused(key, f"{FRACTURE} takes {key} from materials.<m>"))
    out += [refused("plane", f"{FRACTURE} solves the 3d body; plane is a 2D key"),
            refused("gauge_pressure", f"{FRACTURE} loads by traction (a fixed global vector); a pressure on a "
                                      "crack face is not modelled"),
            refused("body_force_density", f"{FRACTURE} takes no body force; load by traction or prescribed "
                                          "displacement"),
            refused("gravitational_acceleration", f"{FRACTURE} takes no body force; load by traction or prescribed "
                                                  "displacement"),
            refused("force", "point loads are not supported; give a traction on a boundary"),
            refused("model", f"{FRACTURE} names its crack density AT1 or AT2 by crack_density"),
            refused("initial_damage", f"{FRACTURE} starts intact except along initial_cracks"),
            refused("element_order", f"{FRACTURE} solves on linear tetrahedra; element_order is not taken"),
            refused("staggered_scheme", f"the 3D engine of {FRACTURE} has alternate minimisation only"),
            refused("absolute_pressure", "an absolute pressure is not a load; give the gauge_pressure (the pressure "
                                         "above the surroundings)", "E-ABSOLUTE-AS-LOAD")]
    out += [refused(key, f"{FRACTURE} has no heat; it is isothermal") for key in nl._HEAT_KEYS]
    out += nl._overrides({FRACTURE: list(MATERIAL_KEYS)})
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{FRACTURE} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{FRACTURE} takes a 3d component")
    return None


# ----------------------------------------------------------------------------- validation

def _entry(doc):
    name, p = next(iter(doc.si["physics"].items()))
    return name, p, f"physics.{name}"


def load_factors(p) -> list:
    return [float(v) for v in p["load_factors"]]


def options(p) -> dict:
    """The optional engine keys, given or defaulted (SI)."""
    out = {key: p.get(key, default) for key, default in DEFAULTS.items()}
    out["staggered_iteration_limit"] = int(out["staggered_iteration_limit"])
    for key in ("residual_stiffness", "damage_tolerance", "energy_tolerance"):
        out[key] = float(out[key])
    return out


def save_history(p) -> str:
    return p.get("save_history", "damage")


def maximum_saved_bytes(p) -> int:
    return int(p.get("maximum_saved_bytes", DEFAULT_MAXIMUM_SAVED_BYTES))


def _accepted_reasons(doc):
    name = next(iter(doc.si["physics"]))
    return ((doc.data.get("physics") or {}).get(name, {}).get("accept")) or {}


def _domain_box(doc):
    d = doc.component.domain
    return np.array([[t3._metres(d[k]) for k in ("xmin", "ymin", "zmin")],
                     [t3._metres(d[k]) for k in ("xmax", "ymax", "zmax")]])


_BOUNDARY_KEYS = (("supports", "A support"), ("prescribed_displacement", "A prescribed displacement"),
                  ("traction", "A load"))


def material_name(doc):
    """The one material of the body."""
    return next(iter(t3._plan(doc).regions.values()))


def validate(doc) -> None:
    name, p, path, plan, _comp = nl._validate_common(doc, FRACTURE, ("youngs_modulus", "poisson_ratio"),
                                                       _BOUNDARY_KEYS)
    used = list(dict.fromkeys(plan.regions.values()))
    if len(used) != 1:
        _refuse(f"materials: {FRACTURE} takes one material for the whole body (the engine's constants are scalars); "
                f"the component uses {used}", "materials")
    mname = used[0]
    record = doc.si["materials"][mname]
    if "critical_energy_release_rate" not in record:
        _refuse(f"materials.{mname}.critical_energy_release_rate: {FRACTURE} needs critical_energy_release_rate "
                "(no default)", f"materials.{mname}.critical_energy_release_rate", "E-KEY-MISSING")
    if not float(record["youngs_modulus"]) > 0:
        _refuse("youngs_modulus: expected a positive modulus", f"materials.{mname}.youngs_modulus", "E-DOMAIN")
    if not -1 < float(record["poisson_ratio"]) < 0.5:
        _refuse("poisson_ratio: must lie in (-1, 0.5)", f"materials.{mname}.poisson_ratio", "E-DOMAIN")
    if not float(record["critical_energy_release_rate"]) > 0:
        _refuse("critical_energy_release_rate: must be > 0", f"materials.{mname}.critical_energy_release_rate",
                "E-DOMAIN")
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
    if not opts["damage_tolerance"] <= 1:
        _refuse("damage_tolerance: must be at most 1", f"{path}.damage_tolerance", "E-DOMAIN")
    if not opts["staggered_iteration_limit"] >= 1:
        _refuse("staggered_iteration_limit: at least 1", f"{path}.staggered_iteration_limit", "E-DOMAIN")
    if not maximum_saved_bytes(p) >= 1:
        _refuse("maximum_saved_bytes: at least 1", f"{path}.maximum_saved_bytes", "E-DOMAIN")
    if p.get("linear_solver") == "amg-cg":
        try:
            import pyamg  # noqa: F401
        except ImportError:
            _refuse(f'{path}.linear_solver: "amg-cg" needs PyAMG, an optional dependency: pip install '
                    '"galerkin[amg]"', f"{path}.linear_solver")
    held = {key: set(comps) for key, comps in (p.get("prescribed_displacement") or {}).items()}
    for tag, vector in (p.get("traction") or {}).items():
        for i, c in enumerate(COMPONENTS):
            if c in held.get(tag, set()) and float(vector[i]) != 0:
                _refuse(f"{path}.traction.{tag}: nonzero {c} traction on a boundary whose {c} displacement is "
                        "prescribed", f"{path}.traction.{tag}")
    cracks = p.get("initial_cracks") or []
    if len(cracks) > MAXIMUM_CRACKS:
        _refuse(f"{path}.initial_cracks: at most {MAXIMUM_CRACKS} polygons ({len(cracks)} given)",
                f"{path}.initial_cracks", "E-DOMAIN")
    box = _domain_box(doc)
    for i, crack in enumerate(cracks):
        at = f"{path}.initial_cracks[{i}]"
        extra = sorted(set(crack) - {"polygon"})
        if extra:
            _refuse(f"{at}.{extra[0]}: a crack takes polygon (a planar convex polygon of 3 to 16 vertices)",
                    f"{at}.{extra[0]}", "E-KEY-UNKNOWN")
        crack_plane(crack["polygon"], f"{at}.polygon", box)


def crack_plane(polygon, at, box=None):
    """``(vertices (n, 3), centre, unit normal, (u, v) in-plane basis, size)`` of a planar convex polygon in metres;
    E-DOMAIN for a polygon with a vertex outside the box, of fewer than 3 or more than 16 vertices, with no area,
    not planar within CRACK_TOLERANCE of its size or not convex."""
    lo, hi = POLYGON_VERTICES
    if not lo <= len(polygon) <= hi:
        _refuse(f"{at}: a crack polygon has {lo} to {hi} vertices ({len(polygon)} given)", at, "E-DOMAIN")
    for k, point in enumerate(polygon):
        if len(point) != 3:
            _refuse(f"{at}[{k}]: give the position [x, y, z]", f"{at}[{k}]", "E-VALUE-FORM")
    x = np.array([[float(v) for v in point] for point in polygon])
    size = float(np.ptp(x, axis=0).max())
    if box is not None:
        tol = CRACK_TOLERANCE * float(np.ptp(box, axis=0).max())
        for k, point in enumerate(x):
            if np.any(point < box[0] - tol) or np.any(point > box[1] + tol):
                _refuse(f"{at}[{k}]: the vertex lies outside the component's domain", f"{at}[{k}]", "E-DOMAIN")
    centre = x.mean(axis=0)
    normal = np.zeros(3)
    for k in range(len(x)):                                  # Newell's normal
        normal += np.cross(x[k] - centre, x[(k + 1) % len(x)] - centre)
    length = float(np.linalg.norm(normal))
    if not size > 0 or not length > (CRACK_TOLERANCE * size) ** 2:
        _refuse(f"{at}: the polygon has no area (its vertices coincide or lie on one line)", at, "E-DOMAIN")
    normal /= length
    off = np.abs((x - centre) @ normal)
    if off.max() > CRACK_TOLERANCE * size:
        k = int(np.argmax(off))
        _refuse(f"{at}[{k}]: the polygon is not planar (vertex {k} is {off[k]:.3g} m off the plane of the polygon, "
                f"above {CRACK_TOLERANCE:g} of its size); an initial crack is a planar polygon", f"{at}[{k}]",
                "E-DOMAIN")
    u = x[np.argmax(np.linalg.norm(x - centre, axis=1))] - centre
    u -= (u @ normal) * normal
    u /= np.linalg.norm(u)
    v = np.cross(normal, u)
    q = np.column_stack([(x - centre) @ u, (x - centre) @ v])
    e = np.roll(q, -1, axis=0) - q
    turn = e[:, 0] * np.roll(e, -1, axis=0)[:, 1] - e[:, 1] * np.roll(e, -1, axis=0)[:, 0]
    if np.any(turn < -(CRACK_TOLERANCE * size) ** 2) or not np.all(np.linalg.norm(e, axis=1) > CRACK_TOLERANCE * size):
        _refuse(f"{at}: the polygon is not convex (or two consecutive vertices coincide); give the vertices of a "
                "convex polygon in order around it", at, "E-DOMAIN")
    return x, centre, normal, (u, v), size


# ----------------------------------------------------------------------------- initial cracks on the mesh

def _clip(subject, clip):
    """Sutherland-Hodgman: the convex polygon ``subject`` (m, 2) clipped by the counter-clockwise convex ``clip``."""
    out = subject
    for k in range(len(clip)):
        if not len(out):
            break
        a, b = clip[k], clip[(k + 1) % len(clip)]
        e = b - a
        side = e[0] * (out[:, 1] - a[1]) - e[1] * (out[:, 0] - a[0])
        kept = []
        for i in range(len(out)):
            p, q = out[i], out[(i + 1) % len(out)]
            sp, sq = side[i], side[(i + 1) % len(out)]
            if sp >= 0:
                kept.append(p)
            if (sp >= 0) != (sq >= 0):
                kept.append(p + (q - p) * (sp / (sp - sq)))
        out = np.array(kept).reshape(-1, 2)
    return out


def _area(poly):
    if len(poly) < 3:
        return 0.0
    return 0.5 * abs(_signed_area(poly))


def _signed_area(q):
    return 0.5 * float(np.sum(q[:, 0] * np.roll(q[:, 1], -1) - q[:, 1] * np.roll(q[:, 0], -1)))


def _section(corners, s, tol):
    """The points (k, 3) where the plane cuts a tetrahedron (corners (4, 3), signed distances s (4,))."""
    pts = [corners[i] for i in range(4) if abs(s[i]) <= tol]
    for i in range(4):
        for j in range(i + 1, 4):
            if (s[i] > tol and s[j] < -tol) or (s[i] < -tol and s[j] > tol):
                pts.append(corners[i] + (corners[j] - corners[i]) * (s[i] / (s[i] - s[j])))
    return np.array(pts).reshape(-1, 3)


def _hull(q):
    """The points (k, 2) of a convex set ordered counter-clockwise around their mean."""
    c = q.mean(axis=0)
    return q[np.argsort(np.arctan2(q[:, 1] - c[1], q[:, 0] - c[0]))]


def polygon_distance(points, centre, normal, basis, q):
    """Distance (P,) of points to the planar convex polygon of in-plane vertices q (n, 2), counter-clockwise."""
    u, v = basis
    r = points - centre
    s = r @ normal
    p2 = np.column_stack([r @ u, r @ v])
    inside = np.ones(len(points), dtype=bool)
    edge = np.full(len(points), np.inf)
    for k in range(len(q)):
        a, b = q[k], q[(k + 1) % len(q)]
        e = b - a
        inside &= e[0] * (p2[:, 1] - a[1]) - e[1] * (p2[:, 0] - a[0]) >= 0
        t = np.clip(((p2 - a) @ e) / (e @ e), 0.0, 1.0)
        edge = np.minimum(edge, np.linalg.norm(p2 - (a + t[:, None] * e), axis=1))
    planar = np.where(inside, 0.0, edge)
    return np.sqrt(s * s + planar * planar)


def longest_edges(nodes, tets):
    """The longest edge (T,) of each tetrahedron."""
    q = nodes[tets]
    return np.max(np.stack([np.linalg.norm(q[:, i] - q[:, j], axis=1)
                            for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))], axis=1), axis=1)


def crossed_tetrahedra(nodes, tets, polygon):
    """The tetrahedra whose section by the plane of ``polygon`` (metres) overlaps the polygon in a positive area,
    and ``(centre, normal, basis, in-plane vertices counter-clockwise, size)``."""
    x, centre, normal, basis, size = crack_plane(polygon, "initial_cracks")
    u, v = basis
    q = np.column_stack([(x - centre) @ u, (x - centre) @ v])
    if _signed_area(q) < 0:
        q = q[::-1]
    tol = CRACK_TOLERANCE * size
    s = (nodes - centre) @ normal
    st = s[tets]
    cand = np.flatnonzero((st.min(axis=1) <= tol) & (st.max(axis=1) >= -tol))
    if len(cand):
        rel = nodes[tets[cand]] - centre
        p2 = np.stack([rel @ u, rel @ v], axis=-1)
        lo, hi = q.min(axis=0) - tol, q.max(axis=0) + tol
        cand = cand[np.all((p2.max(axis=1) >= lo) & (p2.min(axis=1) <= hi), axis=1)]
    crossed = []
    floor = (CRACK_TOLERANCE * size) ** 2
    for t in cand:
        pts = _section(nodes[tets[t]], st[t], tol)
        if len(pts) < 3:
            continue
        sec = _hull(np.column_stack([(pts - centre) @ u, (pts - centre) @ v]))
        if _area(_clip(sec, q)) > floor:
            crossed.append(int(t))
    return np.array(crossed, dtype=np.int64), (centre, normal, basis, q, size)


def _uncovered(nodes, tets, crossed, centre, basis, q):
    """A point of the polygon that no crossed tetrahedron holds (the polygon leaves the meshed body there), or None."""
    u, v = basis
    if not len(crossed):
        return centre
    h = float(longest_edges(nodes, tets[crossed]).min())
    c2 = q.mean(axis=0)
    n = max(2, int(math.ceil(float(np.ptp(q, axis=0).max()) / (0.5 * h))))
    pts = []
    shrink = 1.0 - 1e-6
    for k in range(len(q)):                      # a grid on each fan triangle (centre, q[k], q[k + 1])
        a, b = q[k] - c2, q[(k + 1) % len(q)] - c2
        for i in range(n + 1):
            for j in range(n + 1 - i):
                pts.append(c2 + shrink * (a * i + b * j) / n)
    pts = np.array(pts)
    points = centre + pts[:, :1] * u + pts[:, 1:] * v
    corners = nodes[tets[crossed]]
    held = np.zeros(len(points), dtype=bool)
    for start in range(0, len(crossed), 512):
        c = corners[start:start + 512]
        inv = np.linalg.inv(np.stack([c[:, 1] - c[:, 0], c[:, 2] - c[:, 0], c[:, 3] - c[:, 0]], axis=-1))
        lam = np.einsum("tij,ptj->pti", inv, points[:, None, :] - c[None, :, 0])
        held |= ((lam >= -1e-9).all(axis=2) & (lam.sum(axis=2) <= 1 + 1e-9)).any(axis=1)
    return None if held.all() else points[np.flatnonzero(~held)[0]]


#: the points along a polygon edge that decide whether it lies on the body's boundary or on another initial crack
EDGE_SAMPLES = (0.1, 0.3, 0.5, 0.7, 0.9)
#: a point offset this fraction of the shortest crossed tetrahedron's longest edge out of an edge, in the crack's
#: plane, lies outside the meshed body when the edge lies on the body's boundary
EDGE_OFFSET = 1e-4


def _inside_mesh(points, nodes, tets):
    """Whether each point (P, 3) lies in a tetrahedron of ``tets``."""
    corners = nodes[tets]
    inside = np.zeros(len(points), dtype=bool)
    lo, hi = corners.min(axis=1), corners.max(axis=1)
    for start in range(0, len(tets), 4096):
        c, l_, h_ = corners[start:start + 4096], lo[start:start + 4096], hi[start:start + 4096]
        for k in np.flatnonzero(~inside):
            near = np.flatnonzero(np.all((points[k] >= l_ - 1e-12) & (points[k] <= h_ + 1e-12), axis=1))
            if not len(near):
                continue
            cc = c[near]
            inv = np.linalg.inv(np.stack([cc[:, 1] - cc[:, 0], cc[:, 2] - cc[:, 0], cc[:, 3] - cc[:, 0]], axis=-1))
            lam = np.einsum("tij,tj->ti", inv, points[k] - cc[:, 0])
            if ((lam >= -1e-9).all(axis=1) & (lam.sum(axis=1) <= 1 + 1e-9)).any():
                inside[k] = True
    return inside


def _half_plane(poly, a, normal, offset):
    """The convex polygon ``poly`` (m, 2) cut to the points p with (p - a) . normal >= offset."""
    side = (poly - a) @ normal - offset
    kept = []
    for i in range(len(poly)):
        j = (i + 1) % len(poly)
        if side[i] >= 0:
            kept.append(poly[i])
        if (side[i] >= 0) != (side[j] >= 0):
            kept.append(poly[i] + (poly[j] - poly[i]) * (side[i] / (side[i] - side[j])))
    return np.array(kept).reshape(-1, 2)


def _inner_edges(nodes, tets, centre, basis, q, others, h):
    """Per edge of the polygon (q[k] to q[k + 1], counter-clockwise), whether it lies inside the body: not on the
    body's boundary (a point just outside it in the crack's plane is outside the mesh) and not on another initial
    crack (a joint: ``others`` are the other polygons' (centre, normal, basis, q))."""
    u, v = basis
    out = []
    for k in range(len(q)):
        a, b = q[k], q[(k + 1) % len(q)]
        e = b - a
        outward = np.array([e[1], -e[0]]) / float(np.linalg.norm(e))
        flat = np.array([a + t * e for t in EDGE_SAMPLES])
        on_line = centre + flat[:, :1] * u + flat[:, 1:] * v
        shifted = flat + EDGE_OFFSET * h * outward
        outside = centre + shifted[:, :1] * u + shifted[:, 1:] * v
        boundary = not _inside_mesh(outside, nodes, tets).any()
        scale = float(np.ptp(nodes, axis=0).max())
        joint = any(bool(np.all(polygon_distance(on_line, *other) <= 1e-9 * scale)) for other in others)
        out.append(not boundary and not joint)
    return out


def crack_hold(doc, mesh):
    """``({node: 1.0}, [per crack: {"hold_radius", "held_nodes", "crossed_tetrahedra", "inner_edges_moved"}])``: the
    damage the initial cracks hold. The hold radius r is the longest edge of the tetrahedra the polygon crosses. The
    hold reaches r past the polygon, so each edge inside the body is first moved in by r within the crack's plane
    (the held crack is as large as written); an edge on the body's boundary or on another initial crack (a joint)
    stays. Every node within r of that polygon is held. A polygon that leaves the meshed body (crosses a void or
    runs outside), or that the moved edges leave no area of, is refused (E-DOMAIN)."""
    name, p, path = _entry(doc)
    nodes = np.asarray(mesh.nodes, dtype=float)
    tets = np.asarray(mesh.tets, dtype=np.int64)
    cracks = p.get("initial_cracks") or []
    planes = []
    for i, crack in enumerate(cracks):
        at = f"{path}.initial_cracks[{i}]"
        crossed, (centre, normal, basis, q, _size) = crossed_tetrahedra(nodes, tets, crack["polygon"])
        gap = _uncovered(nodes, tets, crossed, centre, basis, q)
        if gap is not None:
            _refuse(f"{at}: the polygon leaves the meshed body near ({gap[0]:.6g} m, {gap[1]:.6g} m, {gap[2]:.6g} m) "
                    "(it crosses a void or runs outside the component); a crack lies in the material, its edges "
                    "may touch the boundary", at, "E-DOMAIN")
        planes.append((crossed, centre, normal, basis, q))
    held, report = {}, []
    for i, (crossed, centre, normal, basis, q) in enumerate(planes):
        at = f"{path}.initial_cracks[{i}]"
        lengths = longest_edges(nodes, tets[crossed])
        radius = float(lengths.max())
        others = [(c, n, b, w) for j, (_t, c, n, b, w) in enumerate(planes) if j != i]
        inner = _inner_edges(nodes, tets, centre, basis, q, others, float(lengths.min()))
        shrunk = q
        for k in np.flatnonzero(inner):
            a, b = q[k], q[(k + 1) % len(q)]
            e = b - a
            shrunk = _half_plane(shrunk, a, np.array([-e[1], e[0]]) / float(np.linalg.norm(e)), radius)
            if len(shrunk) < 3:
                break
        size = float(np.ptp(q, axis=0).max())
        if len(shrunk) < 3 or _area(shrunk) <= (CRACK_TOLERANCE * size) ** 2:
            _refuse(f"{at}: the polygon has no area left when its {sum(inner)} edge(s) inside the body are each moved "
                    f"in by its hold radius r = {radius:.6g} m (the hold reaches r past them); it must reach more "
                    f"than {radius:.6g} m in from each such edge, more than {2 * radius:.6g} m across between two "
                    "opposite ones; refine the mesh along it (r is the longest edge of the tetrahedra it crosses)",
                    at, "E-DOMAIN")
        close = np.flatnonzero(polygon_distance(nodes, centre, normal, basis, shrunk) <= radius * (1 + 1e-12))
        for n in close:
            held[int(n)] = 1.0
        report.append({"hold_radius": radius, "held_nodes": int(len(close)), "crossed_tetrahedra": int(len(crossed)),
                       "inner_edges_moved": int(sum(inner))})
    return dict(sorted(held.items())), report


def held_band_toughness(model, length_scale, radius) -> float:
    """The closed-form surface energy per area of a held band of half-width ``radius`` with the optimal profile
    outside it, as a multiple of Gc: 1 + 2 r / (c_w l) (AT2 c_w = 2, AT1 c_w = 8/3)."""
    cw = 2.0 if model == "AT2" else 8.0 / 3.0
    return 1.0 + 2.0 * radius / (cw * float(length_scale))


# ----------------------------------------------------------------------------- estimates before the solve

def seconds_per_iteration(tets, split, mode) -> float:
    """Seconds per staggered iteration of a mesh of ``tets`` tetrahedra, from COST_TABLE (log-log interpolation
    through the solver's two points, extended by their segment), times SPLIT_COST_FACTOR for a split other than
    "none"."""
    (t0, s0), (t1, s1) = COST_TABLE[mode]
    slope = math.log(s1 / s0) / math.log(t1 / t0)
    return s0 * (tets / t0) ** slope * (1.0 if split == "none" else SPLIT_COST_FACTOR)


def linear_mode(p, free):
    """The displacement solve the engine takes: "direct" or "amg-cg"."""
    from galerkin.phase_field_fracture3d import DIRECT_LIMIT
    mode = p.get("linear_solver", "auto")
    if mode != "auto":
        return mode
    return "direct" if free <= DIRECT_LIMIT else "amg-cg"


def estimate_cost(tets, free, split, mode, history_bytes=0) -> dict:
    """The cost estimate from the engine page's table: tetrahedra, free unknowns, the solver, seconds per staggered
    iteration, a step below onset (BELOW_ONSET_ITERATIONS) and an onset step (ONSET_ITERATIONS), and the peak
    memory in GB (MEMORY_TABLE scaled linearly, plus the engine's histories)."""
    per = seconds_per_iteration(tets, split, mode)
    gb, at = MEMORY_TABLE[mode]
    return {"tetrahedra": int(tets), "free_unknowns": int(free), "linear_solver": mode,
            "seconds_per_iteration": per, "below_onset_seconds": BELOW_ONSET_ITERATIONS * per,
            "onset_seconds": ONSET_ITERATIONS * per, "memory_gb": gb * tets / at + history_bytes / 1e9}


def estimate_storage(nodes, tets, steps, history, names=1) -> dict:
    """The bytes of fields.npz (uncompressed: the arrays exactly, the summary metadata estimated) for the chosen and
    for every ``save_history``, and of the engine's in-memory histories (its HISTORY_LIMIT_BYTES figure)."""
    base = 8 * (3 * nodes + 4 * tets + tets + steps + 3 * nodes + nodes + 9 * tets + nodes)
    base += METADATA_BYTES + steps * (METADATA_BYTES_PER_STEP + METADATA_BYTES_PER_STEP_NAME * names)
    per_step = {"none": 0, "damage": 8 * nodes, "all": 32 * nodes}
    by = {k: int(base + steps * v) for k, v in per_step.items()}
    return {"nodes": int(nodes), "tetrahedra": int(tets), "steps": int(steps), "save_history": history,
            "saved_bytes": by[history], "saved_bytes_by_history": by,
            "engine_history_bytes": int(steps * nodes * 7 * 8)}


def _bytes(b):
    return f"{b / 1024 ** 3:.3g} GiB" if b >= 1024 ** 3 / 10 else f"{b / 1024 ** 2:.3g} MiB"


def _duration(seconds):
    if seconds < 120:
        return f"{seconds:.3g} s"
    if seconds < 7200:
        return f"{seconds / 60:.3g} min"
    return f"{seconds / 3600:.3g} h"


def cost_words(cost):
    return (f"{cost['tetrahedra']:,} tetrahedra, {cost['free_unknowns']:,} free displacement unknowns, solver "
            f"{cost['linear_solver']}; about {cost['seconds_per_iteration']:.3g} s per staggered iteration, {MACHINE}; "
            f"a step below a crack's onset ({BELOW_ONSET_ITERATIONS} iterations) about "
            f"{_duration(cost['below_onset_seconds'])} and a step in which a crack starts (up to "
            f"{ONSET_ITERATIONS:,} iterations) up to {_duration(cost['onset_seconds'])}, both {MACHINE} (one "
            f"thread; scale by your own rate); peak memory about {cost['memory_gb']:.3g} GB with the histories; "
            f"{SMALL_MESH_NOTE}")


def storage_words(storage, limit):
    by = storage["saved_bytes_by_history"]
    return (f"fields.npz about {_bytes(storage['saved_bytes'])} uncompressed with save_history "
            f"\"{storage['save_history']}\" ({storage['nodes']:,} nodes, {storage['steps']} load steps; \"damage\" "
            f"{_bytes(by['damage'])}, \"all\" {_bytes(by['all'])}, \"none\" {_bytes(by['none'])}); the engine keeps "
            f"{_bytes(storage['engine_history_bytes'])} of histories in memory; maximum_saved_bytes {limit:,}")


def _adder(doc):
    """``add(code, where, words)``: the diagnostic, acknowledged when ``physics.<n>.accept`` gives a reason for its code
    (an engine code's accept names each warning; the document's diagnostic list matches those)."""
    from physmat.units import Diagnostic
    from .diagnostics import acknowledge, is_engine_code
    accepted = _accepted_reasons(doc)

    def add(code, where, words):
        found = Diagnostic(code, where, words)
        reason = None if is_engine_code(code) else accepted.get(code)
        doc.diagnostics.append(found if reason is None else acknowledge(found, reason))
    return add


def check_estimates(doc, mesh, free):
    """The storage and cost diagnostics and refusals, before the solve. Returns ``(storage, cost)``."""
    from galerkin.phase_field_fracture3d import HISTORY_LIMIT_BYTES
    name, p, path = _entry(doc)
    add = _adder(doc)
    steps = len(p["load_factors"])
    names = max(1, len(p.get("supports") or {}) + len(p.get("prescribed_displacement") or {}))
    storage = estimate_storage(int(mesh.num_nodes), int(mesh.num_tets), steps, save_history(p), names)
    if not doc.si["results"]["save_fields"]:
        storage["saved_bytes"] = 0
    limit = maximum_saved_bytes(p)
    words = storage_words(storage, limit)
    add("I-PHASE-FIELD-STORAGE", f"{path}.save_history", words)
    if storage["engine_history_bytes"] > HISTORY_LIMIT_BYTES:
        _refuse(f"{path}.load_factors: the engine keeps {steps} load steps × {storage['nodes']:,} nodes × 7 × 8 bytes "
                f"= {_bytes(storage['engine_history_bytes'])} of histories in memory, above its HISTORY_LIMIT_BYTES "
                f"({_bytes(HISTORY_LIMIT_BYTES)}); give fewer load_factors or a coarser mesh.element_size",
                f"{path}.load_factors", "E-PHASE-FIELD-STORAGE")
    if storage["saved_bytes"] > limit:
        _refuse(f"{path}.save_history: {words}, above maximum_saved_bytes. Give fewer load_factors, save_history "
                f"\"damage\" or \"none\", or a coarser mesh.element_size; or raise {path}.maximum_saved_bytes to at "
                f"least {storage['saved_bytes']:,}", f"{path}.save_history", "E-PHASE-FIELD-STORAGE")
    if storage["saved_bytes"] > STORAGE_WARNING_FRACTION * limit:
        add("W-PHASE-FIELD-STORAGE", f"{path}.save_history",
            f"large saved results: {words} (above a quarter of maximum_saved_bytes)")
    cost = estimate_cost(int(mesh.num_tets), free, p["split"], linear_mode(p, free), storage["engine_history_bytes"])
    words = cost_words(cost)
    add("I-PHASE-FIELD-COST", "mesh", words)
    reasons = []
    if cost["tetrahedra"] > WARN_TETRAHEDRA:
        reasons.append(f"the mesh has more than {WARN_TETRAHEDRA:,} tetrahedra, the engine page's practical size")
    if cost["onset_seconds"] > WARN_ONSET_SECONDS:
        reasons.append(f"a step in which a crack starts may take {_duration(cost['onset_seconds'])}, above "
                       f"{_duration(WARN_ONSET_SECONDS)}, {MACHINE}")
    if reasons:
        add("W-PHASE-FIELD-COST", "mesh", f"a long phase-field run: {'; '.join(reasons)}. {words}")
    return storage, cost


def check_tetrahedra(mesh):
    """Refuse a mesh of more than MAXIMUM_TETRAHEDRA tetrahedra (E-DOMAIN at mesh.element_size), naming the engine
    API's own bound for those who call it directly."""
    from galerkin.phase_field_fracture3d import MAX_TETS
    tets = int(mesh.num_tets)
    if tets > MAXIMUM_TETRAHEDRA:
        _refuse(f"mesh.element_size: {tets:,} tetrahedra; {FRACTURE} documents solve at most "
                f"{MAXIMUM_TETRAHEDRA:,} (coarsen mesh.element_size away from the crack path). The engine API, "
                "galerkin.phase_field_fracture3d.solve_phase_field_fracture_3d, accepts up to "
                f"{MAX_TETS:,} tetrahedra (its MAX_TETS) for anyone who calls it directly.", "mesh.element_size",
                "E-DOMAIN")


def check_size(doc, mesh, fixed):
    """The size refusals before the solve: the kind's MAXIMUM_TETRAHEDRA, the engine's MAX_FREE_DOFS and, for a
    forced "direct", its DIRECT_FORCED_LIMIT. Returns the free displacement unknowns."""
    from galerkin.phase_field_fracture3d import DIRECT_FORCED_LIMIT, MAX_FREE_DOFS
    name, p, path = _entry(doc)
    check_tetrahedra(mesh)
    free = 3 * int(mesh.num_nodes) - len(fixed)
    if free > MAX_FREE_DOFS:
        _refuse(f"mesh: {free:,} free displacement unknowns, above the engine's MAX_FREE_DOFS = {MAX_FREE_DOFS:,}; "
                "coarsen mesh.element_size", "mesh", "E-DOMAIN")
    if p.get("linear_solver") == "direct" and free > DIRECT_FORCED_LIMIT:
        _refuse(f"{path}.linear_solver: \"direct\" is refused above {DIRECT_FORCED_LIMIT:,} free displacement "
                f"unknowns ({free:,}: its factor would not fit in memory); use \"auto\" or \"amg-cg\"",
                f"{path}.linear_solver", "E-DOMAIN")
    return free


def _resolution_before(doc, mesh, ell):
    from physmat.units import Diagnostic
    longest = float(longest_edges(np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets)).max())
    if longest > RESOLUTION_LIMIT * ell:
        doc.diagnostics.append(Diagnostic(
            "W-RESOLUTION", "mesh", f"the longest tetrahedron edge is {longest / ell:.3g} length_scale (above "
            f"{RESOLUTION_LIMIT:g}): the damage band is resolved only where the tetrahedra are at most "
            "length_scale / 2; refine the mesh wherever a crack may run"))


# ----------------------------------------------------------------------------- the solve

def engine():
    from galerkin.phase_field_fracture3d import solve_phase_field_fracture_3d
    return solve_phase_field_fracture_3d


def prepare(doc, mesh, route, built):
    """The checks and inputs before the solve, in order: the size, the supports and prescribed displacements, the
    rigid motions, the loads, the initial cracks, the storage and cost estimates and the resolution. Returns
    ``(kwargs, load_mesh, by_key, axes, storage, cost)``."""
    name, p, path = _entry(doc)
    check_tetrahedra(mesh)
    fixed, by_key, axes = nl.displacement_inputs(doc, mesh, built)
    free = check_size(doc, mesh, fixed)
    m3.check_rigid_motions(doc, mesh, fixed, route)
    traction, load_mesh = m3._load_inputs(doc, mesh, built, axes)
    held, _report = crack_hold(doc, mesh)
    storage, cost = check_estimates(doc, mesh, free)
    record = doc.si["materials"][material_name(doc)]
    kwargs = {"youngs_modulus": float(record["youngs_modulus"]), "poisson_ratio": float(record["poisson_ratio"]),
              "critical_energy_release_rate": float(record["critical_energy_release_rate"]),
              "length_scale": float(p["length_scale"]), "prescribed_displacement": fixed,
              "load_factors": load_factors(p), "model": p["crack_density"], "split": p["split"],
              "traction": traction or None, "prescribed_damage": held or None,
              "linear_solver": p.get("linear_solver", "auto"), **options(p)}
    _resolution_before(doc, mesh, kwargs["length_scale"])
    return kwargs, load_mesh, by_key, axes, storage, cost


_FACTOR = re.compile(r"^load factor (?P<s>[^:]+):")


#: the engine's once-per-run warnings that become one diagnostic per run naming all their steps (the steps of a run
#: that stopped and of its converged part again are one set): class name -> (code, the key it is at, words)
_PER_RUN = {
    "PhaseFieldLoadStepWarning": ("W-LOAD-STEP", "load_factors",
                                  "at load steps {steps} the crack grew by more than 2 length_scale in one step while "
                                  "the load rose by more than 10 %; the crack path and area then depend on the load "
                                  "step: add load factors there (the engine warned: {text})"),
    "PhaseFieldCrackClosureWarning": ("W-CRACK-CLOSING", "split",
                                      "at load steps {steps} a crack is pressed shut or sheared and the split drops at "
                                      "least 1 % of the strain energy near it as lost contact; where it is pressed "
                                      "shut the reaction there is too low, while a band that slides can also trip "
                                      "this check and the reaction may then be right (the engine warned: {text})"),
    "PhaseFieldBandLockingWarning": ("W-BAND-LOCKING", "split",
                                     "at load steps {steps} the broken band carries a traction a frictionless crack "
                                     "cannot (it slides, or it is open; or, with no crack closed, the split's energy at "
                                     "the given loads differs by more than 5 % from split \"none\" with the same "
                                     "damage); the reaction there is too large (the engine warned: {text})")}


def engine_warnings(doc, caught, factors):
    """Every warning the engine raised as a document diagnostic, one per code and step (the first message kept):
    PhaseFieldResolutionWarning as W-RESOLUTION at the load factors, one per step it lists (``step_indices``, or a
    message that starts with its load factor); PhaseFieldLoadStepWarning as one W-LOAD-STEP at the load factors and
    PhaseFieldCrackClosureWarning and PhaseFieldBandLockingWarning as one W-CRACK-CLOSING and one W-BAND-LOCKING at
    the split, each naming all its steps, as the 2D kind gives them; the length-scale warning as W-LENGTH-SCALE and
    PhaseFieldStrengthWarning as W-STRENGTH at the length scale; the near-incompressible UserWarning as W-POISSON at
    the material's poisson_ratio; any other as W-PHASE-FIELD-ENGINE at the physics entry. None is passed on, so
    the run's generic collector (``simcase.engine_warnings``) gives none of them again as W-ENGINE."""
    from galerkin.phase_field_fracture2d import PhaseFieldLengthScaleWarning
    from galerkin.phase_field_fracture3d import (PhaseFieldBandLockingWarning, PhaseFieldCrackClosureWarning,
                                                 PhaseFieldLoadStepWarning, PhaseFieldResolutionWarning,
                                                 PhaseFieldStrengthWarning)
    name, p, path = _entry(doc)
    add = _adder(doc)
    first = {}
    for k, s in enumerate(factors):
        first.setdefault(f"{s:g}", k)
    seen = set()

    def once(code, step, where, words):
        if (code, step) not in seen:
            seen.add((code, step))
            add(code, where, words)

    def steps_of(w):
        steps = getattr(w.message, "step_indices", None)
        if steps is None:
            found = _FACTOR.match(str(w.message))
            step = first.get(found.group("s")) if found else None
            steps = [] if step is None else [step]
        return [int(k) for k in steps]
    per_run = (PhaseFieldLoadStepWarning, PhaseFieldCrackClosureWarning, PhaseFieldBandLockingWarning)
    together = {}
    for w in caught:
        for category in per_run:
            if issubclass(w.category, category):
                held = together.setdefault(category.__name__, [set(), str(w.message)])
                held[0].update(steps_of(w))
    for w in caught:
        text = str(w.message)
        steps = steps_of(w)
        group = next((c.__name__ for c in per_run if issubclass(w.category, c)), None)
        if group is not None:
            code, key, words = _PER_RUN[group]
            all_steps, first_text = together[group]
            once(code, None, f"{path}.{key}", words.format(steps=sorted(all_steps), text=first_text))
            continue
        if issubclass(w.category, PhaseFieldResolutionWarning):
            for step in steps or [None]:
                once("W-RESOLUTION", step, f"{path}.load_factors",
                     (f"load step {step}: " if step is not None else "") + f"the engine warned: {text}")
            continue
        if issubclass(w.category, PhaseFieldStrengthWarning):
            code, where = "W-STRENGTH", f"{path}.length_scale"
        elif issubclass(w.category, PhaseFieldLengthScaleWarning) or text.startswith("length_scale "):
            code, where = "W-LENGTH-SCALE", f"{path}.length_scale"
        elif text.startswith("poisson_ratio "):
            code, where = "W-POISSON", f"materials.{material_name(doc)}.poisson_ratio"
        else:                   # the class first, as W-ENGINE gives it, so that accept can name it
            step = steps[0] if steps else None
            once("W-PHASE-FIELD-ENGINE", step, path, f"{w.category.__name__}: "
                 + (f"load step {step}: " if step is not None else "") + f"the engine warned: {text}")
            continue
        step = steps[0] if steps else None
        once(code, step, where, (f"load step {step}: " if step is not None else "") + f"the engine warned: {text}")


def _call(load_mesh, kwargs, into=None):
    """The engine on the document's arguments, every warning recorded (into ``into`` too, so that the warnings of a
    run that stops are kept)."""
    into = [] if into is None else into
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            solid = engine()(load_mesh, **kwargs)
        finally:
            into.extend(caught)
    return solid, into


def _solve(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.phase_field_fracture2d import PhaseFieldConvergenceError
    name, p, path = _entry(doc)
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    kwargs, load_mesh, by_key, axes, storage, cost = prepare(doc, mesh, route, built)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    stopped = None
    factors = kwargs["load_factors"]
    stopped_warnings = []
    try:
        solid, caught = _call(load_mesh, kwargs, stopped_warnings)
    except PhaseFieldConvergenceError as exc:
        k = int(exc.step_index)
        reason = f"step {k}: {exc}; {stop_advice(str(exc))}"
        if k == 0:
            engine_warnings(doc, stopped_warnings, factors)
            _refuse(f"{path}.load_factors: the path stopped at its first load factor ({reason}); nothing converged, so "
                    "nothing is kept", f"{path}.load_factors", "E-PATH-STOPPED")
        # the converged steps again: the same arithmetic, so the same arrays
        solid, caught = _call(load_mesh, dict(kwargs, load_factors=factors[:k]), stopped_warnings)
        stopped = (float(factors[k - 1]), float(factors[k]), reason)
    except ImportError as exc:            # galerkin's AMG-unavailable error (PyAMG missing)
        _refuse(f"{path}.linear_solver: {exc}", f"{path}.linear_solver")
    except ValueError as exc:
        text = str(exc)
        if text.startswith("mesh: too coarse"):
            _refuse(f"{path}.length_scale: {text}", f"{path}.length_scale", "E-DOMAIN")
        raise DocumentError(f"{path}: {text}", path=path, code="E-CONTRACT") from exc
    for key in ("displacement_history", "damage_history", "reaction_force_history", "stress"):
        if not np.isfinite(np.asarray(getattr(solid, key), dtype=float)).all():
            _refuse(f"{path}: the phase-field solve is not finite; check the material constants and the loads", path,
                    "E-DOMAIN")
    engine_warnings(doc, caught, factors)
    t_solve = time.perf_counter() - t0
    result = Fracture3DRunResult(doc, mesh, route, built, by_key, axes, kwargs, solid, storage, cost,
                                 {"mesh": t_mesh, "solve": t_solve}, stopped)
    printed = [doc.summary(), *result.result_lines()]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    if stopped is not None:
        nl._stop(doc, result, path, stopped[0], stopped[1], stopped[2])
    return result


def run(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    mesh, route, built = nl._build(doc)
    return _solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def fracture3d_mesh(document):
    """The mesh a document is solved on: ``build_thermal3d_mesh``'s result for it (a ``galerkin.Mesh3D`` on the
    extrude route, a ``Mesh3DResult`` on the meshloom route), as ``solve_phase_field_fracture3d`` and
    ``check_phase_field_fracture3d`` take it."""
    from .schema import Document
    doc = document if isinstance(document, Document) else Document.from_dict(copy.deepcopy(document))
    doc.validate()
    doc = doc.copy()
    doc.validate()
    mesh, _route, built = nl._build(doc)
    return mesh if built is None else built


def solve_phase_field_fracture3d(document, mesh, verbose=True):
    """Solve a ``mechanics.phase_field_fracture3d`` document on an existing mesh (``fracture3d_mesh``'s result, or
    on the extrude route its ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit, with no mesh
    time."""
    doc, mesh, route, built = m3._accepted(document, mesh, "solve_phase_field_fracture3d", FRACTURE)
    return _solve(doc, mesh, route, built, 0.0, verbose)


def check_phase_field_fracture3d(document, mesh) -> dict:
    """Every check ``run`` makes before the solve, in its order and words, and the estimates: ``{"storage", "cost",
    "diagnostics"}``, the diagnostics the run would give before solving. Nothing is solved."""
    doc, mesh, route, built = m3._accepted(document, mesh, "check_phase_field_fracture3d", FRACTURE)
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    _kwargs, _load_mesh, _by_key, _axes, storage, cost = prepare(doc, mesh, route, built)
    return {"storage": storage, "cost": cost, "diagnostics": list(doc.diagnostics)}


# ----------------------------------------------------------------------------- results

class Fracture3DRunResult:
    """A ``mechanics.phase_field_fracture3d`` result in SI: ``solid`` is galerkin's ``PhaseFieldFracture3DResult``
    (of the converged steps when the path stopped); row k of every per-step array is load factor k. ``storage`` and
    ``cost`` are the estimates made before the solve."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT
    save = m3._SolidResult.save

    def __init__(self, doc, mesh, route, built, by_key, axes, solver_arguments, solid, storage, cost, timings,
                 stopped=None):
        self.doc, self.mesh, self.route, self.built = doc, mesh, route, built
        self.supports, self.axes = by_key, axes
        self.solver_arguments, self.solid, self.storage, self.cost = solver_arguments, solid, storage, cost
        self.timings, self.stopped = timings, stopped
        self.log = []
        self._reactions = None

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

    @property
    def seconds_per_iteration(self) -> float:
        """The solve's wall time over its staggered iterations: the measured counterpart of the cost estimate."""
        return float(self.timings["solve"]) / max(int(np.sum(self.solid.staggered_iterations)), 1)

    def held_nodes(self):
        held = self.solver_arguments.get("prescribed_damage") or {}
        return np.array(sorted(held), dtype=np.int64)

    def initial_damage(self):
        """(N,): the damage the path starts from, 1 on the held nodes and 0 elsewhere."""
        d = np.zeros(int(self.mesh.num_nodes))
        d[self.held_nodes()] = 1.0
        return d

    def arrays(self) -> dict:
        s = self.solid
        _name, p, _path = _entry(self.doc)
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
               "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "load_factor": np.asarray(s.load_factor, dtype=float),
               "displacement": np.asarray(s.displacement, dtype=float),
               "damage": np.asarray(s.damage, dtype=float),
               "stress": np.asarray(s.stress, dtype=float),
               "initial_damage": self.initial_damage()}
        history = save_history(p)
        if history in ("damage", "all"):
            out["damage_history"] = np.asarray(s.damage_history, dtype=float)
        if history == "all":
            out["displacement_history"] = np.asarray(s.displacement_history, dtype=float)
        return out

    def reaction_by_boundary(self) -> dict:
        """{name: (K, 3)} N: the reaction of each support and prescribed displacement at every step (the consistent
        boundary traction where two names share nodes, as the 3D mechanics kinds read it)."""
        if self._reactions is None:
            faces = nl._faces_by_key(self.doc, self.mesh, self.built, self.axes)
            r = np.asarray(self.solid.reaction_force_history, dtype=float)
            out = {key: np.zeros((len(r), 3)) for key in self.axes}
            for k in range(len(r)):
                for key, force in m3.support_forces(self.mesh.nodes, faces, self.axes, r[k]).items():
                    out[key][k] = force
            self._reactions = out
        return {key: v.copy() for key, v in self._reactions.items()}

    def result_lines(self) -> list:
        s = self.solid
        lines = [f"mesh: {int(self.mesh.num_nodes)} nodes, {int(self.mesh.num_tets)} tetrahedra (P1); {s.model}, split "
                 f"{s.split}, linear solver {s.linear_solver}; {len(s.load_factor)} load steps",
                 f"estimated before the solve: {cost_words(self.cost)}",
                 f"measured: {self.seconds_per_iteration:.3g} s per staggered iteration on this machine"]
        for k, factor in enumerate(np.asarray(s.load_factor)):
            lines.append(f"step {k}: load factor {float(factor):.8g}, {int(s.staggered_iterations[k])} staggered "
                         f"iterations, largest damage {float(np.max(s.damage_history[k])):.6g}, strain energy "
                         f"{float(s.strain_energy[k]):.8g} J, fracture energy {float(s.fracture_energy[k]):.8g} J")
        if self.stopped is not None:
            lines.append(f"stopped at load factor {self.stopped[0]:.12g} (target {self.stopped[1]:.12g}): "
                         f"{self.stopped[2]}")
        return lines

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        doc, s = self.doc, self.solid
        name, p, _path = _entry(doc)
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "time_axis": FIELDS[k][2],
                      "shape": list(a.shape), "components": FIELDS[k][3]} for k, a in arrays.items()}
        table = t3._region_materials(doc, self.mesh)
        regions = np.asarray(self.mesh.regions)
        gc = float(self.solver_arguments["critical_energy_release_rate"])
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": FRACTURE,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(fields),
               "coordinate_system": "cartesian", "mesh_route": self.route, "crack_density": p["crack_density"],
               "split": p["split"], "length_scale": vo(float(p["length_scale"]), "length_scale"),
               **{key: self.solver_arguments[key] for key in DEFAULTS},
               "linear_solver": {"given": p.get("linear_solver", "auto"), "used": s.linear_solver},
               "save_history": save_history(p),
               "uniform_strength": vo(float(s.uniform_strength), "stress"),
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(regions == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "materials": results_common.material_summary(doc.si["materials"]),
               "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                        "boundary_tags": sorted(self.mesh.tagged_faces)},
               "estimates": {"saved_bytes": self.storage["saved_bytes"],
                             "saved_bytes_by_history": dict(self.storage["saved_bytes_by_history"]),
                             "engine_history_bytes": self.storage["engine_history_bytes"],
                             "seconds_per_iteration": self.cost["seconds_per_iteration"],
                             "below_onset_step_seconds": self.cost["below_onset_seconds"],
                             "onset_step_seconds": self.cost["onset_seconds"],
                             "memory_gb": self.cost["memory_gb"], "basis": MACHINE,
                             "small_meshes": SMALL_MESH_NOTE,
                             "lower_bound": int(self.mesh.num_tets) < SMALL_MESH_TETRAHEDRA,
                             "measured_seconds_per_iteration": self.seconds_per_iteration},
               "reaction_sign": REACTION_SIGN,
               "supports": dict(p.get("supports") or {}),
               "prescribed_displacement": {k: {c: vo(float(v), "prescribed_displacement") for c, v in comps.items()}
                                           for k, comps in (p.get("prescribed_displacement") or {}).items()},
               "traction": {t: ta(v, "traction") for t, v in (p.get("traction") or {}).items()},
               "other_boundaries": "traction-free",
               "complete": self.complete}
        if not self.complete:
            reached, target, reason = self.stopped
            out["stopped"] = {"at_load_factor": vo(reached, "load_factor"), "target": vo(target, "load_factor"),
                              "reason": reason}
        _held, report = crack_hold(doc, self.mesh)
        out["initial_cracks"] = [
            {"polygon": [ta(v, "position") for v in c["polygon"]], "hold_radius": vo(r["hold_radius"], "length"),
             "held_nodes": r["held_nodes"], "crossed_tetrahedra": r["crossed_tetrahedra"],
             "inner_edges_moved": r["inner_edges_moved"],
             "held_band_toughness": vo(gc * held_band_toughness(p["crack_density"], p["length_scale"],
                                                                r["hold_radius"]), "critical_energy_release_rate")}
            for c, r in zip(p.get("initial_cracks") or [], report)]
        out["held_damage_nodes"] = int(len(self.held_nodes()))
        out["load_factors"] = load_factors(p)
        by_name = self.reaction_by_boundary()
        steps = []
        for k, factor in enumerate(np.asarray(s.load_factor, dtype=float)):
            steps.append({"load_factor": vo(float(factor), "load_factor"),
                          "staggered_iterations": int(s.staggered_iterations[k]),
                          "last_damage_change": float(s.staggered_damage_change[k]),
                          "maximum_damage": float(np.max(s.damage_history[k], initial=0.0)),
                          "linear_solver": s.linear_solver, "linear_iterations": int(s.linear_iterations[k]),
                          "reaction_force": {t: ta(v[k], "reaction_force") for t, v in by_name.items()},
                          "strain_energy": vo(float(s.strain_energy[k]), "strain_energy"),
                          "fracture_energy": vo(float(s.fracture_energy[k]), "fracture_energy"),
                          "external_work": vo(float(s.external_work[k]), "external_work")})
        out["steps"] = steps
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out


def summary_text(doc) -> str:
    from .thermal import _authored
    doc.validate()
    name, p, path = _entry(doc)
    parts = [f"{key} on " + ", ".join(p[key]) for key in ("supports", "prescribed_displacement", "traction")
             if p.get(key)]
    cracks = p.get("initial_cracks") or []
    return "\n".join([
        f"{doc.si['name']} (openphysics 0.3)",
        f"  physics {name}: {FRACTURE}, quasi-static phase-field brittle fracture of a 3d component, "
        f"{p['crack_density']}, split {p['split']}",
        f"  length_scale {_authored(doc, f'{path}.length_scale')}; {len(p['load_factors'])} load factors; "
        f"{len(cracks)} initial crack{'s' if len(cracks) != 1 else ''}; save_history {save_history(p)}",
        f"  {'; '.join(parts)}; other boundaries traction-free",
        f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT}; the size and cost are estimated after meshing, before "
        "the solve",
        f"  mesh: element_size {_authored(doc, 'mesh.element_size')}"])


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset(TYPES), precedence=105,
    validate=validate, run=run, summary=summary_text, result_types=(Fracture3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a stage of phase-field fracture documents; use run(document)",
    slots=fracture_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
