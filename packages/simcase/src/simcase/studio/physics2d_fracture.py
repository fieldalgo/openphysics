# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's phase-field fracture adapter (``physics2d_runs.ADAPTERS['fracture2d']``):
``mechanics.phase_field_fracture2d`` through the public simcase API (``Document``, ``phase_field_fracture2d_mesh``,
``solve_phase_field_fracture2d``), the same mesh and solve as ``simcase.run``.

The record's axis is the load path (the shell's ``path``): one point per kept converged load factor, numbered from 1
as the run's steps, with ``steps`` as for time. At each kept step:

- the damage d at the nodes (the default field) and the displacement u at the nodes (the vector field, ``p1``), with
  |u|, u_x and u_y computed from it (``of_vector``); the initial damage (1 on the nodes the initial cracks hold) is
  one static field, the same at every step;
- per name in ``prescribed_displacement``: the prescribed displacement at the step (λ times the document's value; None
  where the component is free) and the reaction x and y per depth (the summary's; a (node, component) two names hold
  counts for the first name);
- the values: the load factor, the staggered iterations, the last damage change, the largest damage, the strain and
  fracture energies and the external work per depth (the summary's), and whether the path is complete.

The end-of-path stress is not in the record (it is given at the last factor only); it stays in ``fields.npz``. The
fields of at most ``MAX_FIELD_INSTANTS`` steps are kept (all when there are no more; otherwise evenly spaced, the
first and the last included); the rows, the values and the history have every step.

The history is one load–displacement curve: the reaction of the first (name, component) in
``prescribed_displacement`` with a non-zero value, in that component, against its prescribed displacement λ_k × value
(m). A document loaded by traction only gets the reaction of the first support, in the component of the first
non-zero traction, against the load factor. ``history.x.at`` gives the curve's x at each kept step (the marker of the
shown step) and ``history.x.title`` the axis' words.

A path that stops after its first factor (``E-PATH-STOPPED`` with the converged steps as ``partial``, which a child
process's pickle drops) is caught in the child: the record is that of the converged steps, its warnings carry the
stop (code, path and message) and every field's note says "stopped at load factor x of y". A stop at the first factor
is a refusal (nothing converged). ``W-RESOLUTION`` diagnostics are warnings at their paths.

``check_extra`` estimates the triangles (4 A / h², a lower bound when ``mesh.controls`` refine) and the seconds, low
and high (a fit on one thread, labelled an estimate); Run asks above ``CONFIRM_SECONDS`` at the high end. ``bound``
refuses, after meshing and before the solve, a run whose record would exceed the shell's size.
"""
from __future__ import annotations

import hashlib
import math

import numpy as np

import simcase
from simcase import Document, DocumentError

from .physics2d_runs import b64

ID = "fracture2d"
TITLE = "Phase-field fracture"
FRACTURE = "mechanics.phase_field_fracture2d"
TYPES = (FRACTURE,)
#: Studio's bound on the mesh (the kind's own is 200,000). Measured with one thread on the shipped plate's mesh made
#: uniform: 19,716 triangles take 116 s for two load factors (nine staggered iterations), and the time grows about as
#: the cube of the triangles there, so 40,000 would take about nine minutes per factor
MAX_TRIANGLES = 20_000
#: Run asks first when the slow end of the estimate is above this (as the 3D pages' long runs)
CONFIRM_SECONDS = 120
#: seconds of one staggered iteration on T triangles, one thread: the larger of a linear and a cubic fit, measured on
#: the shipped plate (3,024 triangles, 0.10 s) and on its mesh made uniform (6,930 triangles, 0.54 s; 19,716, 12.8 s)
SECONDS_PER_ITERATION_LINEAR, SECONDS_PER_ITERATION_CUBIC = 3.3e-5, 1.7e-12
#: staggered iterations per load factor: a step where the crack stays put (low, the plate's 4 and 5) and the shipped
#: plate's mean with a running crack (37), rounded up (high); an estimate, not a bound
ITERATIONS_LOW, ITERATIONS_HIGH = 5, 40
#: the most steps whose fields a record keeps
MAX_FIELD_INSTANTS = 101
COMPONENTS = ("x", "y")
STOPPED = "stopped at load factor {f} of {of}"


def read(doc: dict) -> Document:
    d = Document.from_dict(doc)
    d.validate()
    return d


def mesh(document):
    return simcase.phase_field_fracture2d_mesh(document)


def triangles(meshed) -> int:
    return int(len(meshed[0].triangles))


def _entry(document):
    name, p = next(iter(document.si["physics"].items()))
    return name, p


def solve(document, meshed):
    """The solve; a path that stops after converged steps gives the result of those steps, the stop kept on it
    (``studio_stop``). A stop at the first factor, and every other refusal, is raised."""
    try:
        return simcase.solve_phase_field_fracture2d(document, meshed)
    except DocumentError as exc:
        partial = getattr(exc, "partial", None)
        if exc.code != "E-PATH-STOPPED" or partial is None:
            raise
        partial.studio_stop = {"code": exc.code, "path": exc.path, "message": str(exc)}
        return partial


def digests(result) -> dict:
    """{name: SHA-256} of every array of ``result.arrays()`` (C order, native float64 or int)."""
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(result.arrays().items())}


#: the field export's table (``physics2d_export``): per load factor the displacement, the damage and the nodal
#: reaction; the stress of the last load factor only; the initial damage static
EXPORT = {t: {"node_coordinates": ("points", None, None), "triangles": ("cells", None, None),
              "triangle_regions": ("region", None, None), "load_factor": ("axis", None, None),
              "displacement": ("point", "time", "vector"), "damage": ("point", "time", None),
              "reaction_force_per_depth": ("point", "time", "vector"), "stress": ("cell", "last", "split"),
              "initial_damage": ("point", None, None)} for t in TYPES}


def result_index(record, k) -> int:
    """The result's load-factor index of the record's kept step ``k`` (its path point's number, counted from 1)."""
    return int(record["path"]["points"][k]["index"]) - 1

# ----------------------------------------------------------------------------- estimates and bounds

def _graded_band(control, features):
    """``(triangles, area)`` of a control grading the size from ``near`` on a line feature to ``far`` at
    ``refinement_distance`` (linear in the distance), on both sides of the line: the integral of 4 / h(d)² over the
    band, 8 L r / (near far), and the band's area 2 r L; None for any other control (then the count is a lower bound)."""
    name = str((control.get("select") or {}).get("provenance", "")).removesuffix(".line")
    keys = ("near", "far", "refinement_distance")
    feature = next((f for f in features if f.get("name") == name and f.get("type") in ("segment", "polyline")), None)
    if feature is None or not all(k in control for k in keys):
        return None
    near, far, r = (float(control[k]) for k in keys)
    pts = feature["points"]
    length = sum(math.dist(a, b) for a, b in zip(pts, pts[1:]))
    if not (0 < near <= far and r > 0 and length > 0):
        return None
    graded = 8 * length * r / (near * far) if far > near else 8 * length * r / near ** 2
    return graded, 2 * r * length


def estimated_triangles(document):
    """``(triangles, lower_bound)``: 4 A / h² of the domain's box, with each control that grades the size away from a
    line (the crack's path) counted over its band (``_graded_band``); a lower bound when another control refines.
    Measured on the shipped plate: 2,560 estimated, 3,024 meshed."""
    m = document.si.get("mesh") or {}
    size = m.get("element_size")
    if not size:
        return None, False
    component = next(iter(document.si["geometry"]["components"].values()))
    d = component["domain"]
    area = (float(d["xmax"]) - float(d["xmin"])) * (float(d["ymax"]) - float(d["ymin"]))   # SI: square metres
    count, lower = 0.0, False
    for control in m.get("controls") or []:
        band = _graded_band(control, component.get("features") or [])
        if band is None:
            lower = True
            continue
        count += band[0]
        area -= band[1]
    return int(round(count + 4 * max(area, 0.0) / float(size) ** 2)), lower


def seconds_per_iteration(triangles_) -> float:
    """The estimated seconds of one staggered iteration on this many triangles (one thread)."""
    return max(SECONDS_PER_ITERATION_LINEAR * triangles_, SECONDS_PER_ITERATION_CUBIC * float(triangles_) ** 3)


def check_extra(document) -> dict:
    """The estimated triangle count and seconds, low and high (estimates, not refusals)."""
    estimated, lower = estimated_triangles(document)
    if estimated is None:
        return {}
    factors = len(_entry(document)[1]["load_factors"])
    per = factors * seconds_per_iteration(estimated)
    return {"estimated_triangles": estimated, "estimated_lower_bound": lower,
            "estimated_seconds_low": per * ITERATIONS_LOW, "estimated_seconds": per * ITERATIONS_HIGH}


#: bytes of a record before base64: per kept step d (float32) and u (2 float32) per vertex; of the mesh once float64
#: coordinates and uint32 triangles; the last step again at the top level (d, u, |u|, u_x, u_y) and the initial damage
BYTES_PER_VERTEX_STEP = 12
MESH_BYTES_PER_VERTEX, MESH_BYTES_PER_TRIANGLE = 16, 12
TOP_BYTES_PER_VERTEX = 28
#: JSON per kept step (the path point, the value rows and the history's marker), per name per kept step (a boundary
#: row), per step of the run (the history's x and series value) and a fixed part (the names, titles and notes),
#: measured on the small plate (2 factors) and on a coarse plate with 40 and 150 factors: the estimate is 1.5 to 1.7 %
#: above the record
JSON_BYTES_PER_STEP, JSON_BYTES_PER_NAME, JSON_BYTES_PER_FACTOR, JSON_BYTES = 580, 100, 32, 2500
RECORD_MARGIN = 1.02


def kept_instants(count) -> list:
    """The steps whose fields the record keeps: all when there are at most MAX_FIELD_INSTANTS, otherwise evenly
    spaced indices, the first and the last included."""
    if count <= MAX_FIELD_INSTANTS:
        return list(range(count))
    return sorted({int(round(i * (count - 1) / (MAX_FIELD_INSTANTS - 1))) for i in range(MAX_FIELD_INSTANTS)})


def record_bytes(vertices, triangles_, boundary_edges, factors, names, document_bytes=0) -> int:
    """The estimated size of a record as the shell counts it (``physics2d_runs.text_of``): its arrays with base64
    (4/3), its rows, the run's envelope (the document, ``document_bytes``, and the digests) and a stop's words, with a
    margin (RECORD_MARGIN)."""
    kept = len(kept_instants(factors))
    raw = kept * BYTES_PER_VERTEX_STEP * vertices
    raw += MESH_BYTES_PER_VERTEX * vertices + MESH_BYTES_PER_TRIANGLE * triangles_ + 8 * boundary_edges
    raw += TOP_BYTES_PER_VERTEX * vertices
    text = (JSON_BYTES_PER_STEP + JSON_BYTES_PER_NAME * names) * kept + JSON_BYTES_PER_FACTOR * factors + JSON_BYTES
    return int((raw * 4 / 3 + text + document_bytes) * RECORD_MARGIN)


def document_size(document) -> int:
    """The bytes of the document as the record keeps it (``physics2d_runs.text_of``)."""
    from .physics2d_runs import text_of
    return len(text_of(document.data))


def bound(document, meshed):
    """A run whose record would exceed the shell's size is refused before the solve."""
    from .physics2d_runs import RECORD_BYTES
    name, p = _entry(document)
    region = meshed[0]
    edges = sum(len(e) for e in region.boundary_edges.values())
    factors = len(p["load_factors"])
    size = record_bytes(len(region.nodes), len(region.triangles), edges, factors, len(p["prescribed_displacement"]),
                        document_size(document))
    if size <= RECORD_BYTES:
        return None
    return {"detail": f"the record of {len(kept_instants(factors))} kept steps on this mesh ({len(region.triangles)} "
                      f"triangles) would hold about {size / 1e6:.3g} MB; Studio keeps at most "
                      f"{RECORD_BYTES / 1e6:.3g} MB (fewer load factors or a coarser mesh); the document still runs in "
                      "full from Python and the command line",
            "code": "E-MESH-COUNT", "path": f"physics.{name}.load_factors"}


# ----------------------------------------------------------------------------- the record

def load_point(p):
    """``(name, component index, value in m)`` of the first prescribed (name, component) with a non-zero value, or
    None when every prescribed displacement is zero (a document loaded by traction only)."""
    for tag, components in p["prescribed_displacement"].items():
        for c, value in components.items():
            if float(value) != 0.0:
                return tag, COMPONENTS.index(c), float(value)
    return None


def traction_component(p) -> int:
    """The component of the first non-zero traction entry (y when there is none)."""
    for vector in (p.get("traction") or {}).values():
        for i, v in enumerate(vector):
            if float(v) != 0.0:
                return i
    return 1


def curve(result):
    """The load–displacement curve: ``{title, unit, x: {values, unit, title}, series, name, component}`` over every
    converged step. x is λ_k × the load point's value (m) and y the load name's reaction in that component (N/m); a
    document loaded by traction only gives the first support's reaction against λ."""
    _n, p = _entry(result.doc)
    factors = np.asarray(result.load_factor, dtype=float)
    reactions = result.reaction_by_boundary()
    point = load_point(p)
    if point is not None:
        tag, c, value = point
        xs = [float(f) * value for f in factors]
        title = (f"Load–displacement: the reaction of {tag} in {COMPONENTS[c]} against its prescribed "
                 f"{COMPONENTS[c]} displacement (the peak load depends on length_scale)")
        x = {"values": xs, "unit": "m", "title": f"{tag} u_{COMPONENTS[c]}"}
    else:
        tag, c = next(iter(p["prescribed_displacement"])), traction_component(p)
        title = (f"The reaction of the support {tag} in {COMPONENTS[c]} against the load factor (the document is "
                 "loaded by traction only; the peak load depends on length_scale)")
        x = {"values": [float(f) for f in factors], "unit": "1", "title": "load factor λ"}
    y = [float(v) for v in reactions[tag][:, c]]
    return {"title": title, "unit": "N/m", "x": x, "series": [{"name": f"{tag} reaction {COMPONENTS[c]}", "values": y}],
            "name": tag, "component": c}


COLUMNS = ({"key": "u_x", "title": "prescribed displacement x", "unit": "m"},
           {"key": "u_y", "title": "prescribed displacement y", "unit": "m"},
           {"key": "reaction_x", "title": "reaction force x per depth", "unit": "N/m"},
           {"key": "reaction_y", "title": "reaction force y per depth", "unit": "N/m"})


def boundary_rows(p, step, factor) -> list:
    """Per name in prescribed_displacement at one step: the prescribed displacement (λ × value; None where free) and
    the reaction (the summary's)."""
    out = []
    for tag, components in p["prescribed_displacement"].items():
        rx, ry = step["reaction_force_per_depth"][tag]["values"]
        out.append({"name": tag,
                    **{f"u_{c}": (factor * float(components[c]) if c in components else None) for c in COMPONENTS},
                    "reaction_x": rx, "reaction_y": ry})
    return out


def step_values(s, step, complete, k, count) -> list:
    rows = [["Engine", f"{s['physics_type']}: {s['crack_density']}, split {s['split']}, plane {s['plane']}", None],
            ["Mesh", f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles (P1)", None],
            ["Length scale", s["length_scale"]["value"], "m"],
            ["Step", f"{k + 1} of {count}", None],
            ["Load factor", step["load_factor"]["value"], None],
            ["Staggered iterations", step["staggered_iterations"], None],
            ["Last damage change", step["last_damage_change"], None],
            ["Largest damage", step["maximum_damage"], None],
            ["Strain energy per depth", step["strain_energy_per_depth"]["value"], "J/m"],
            ["Fracture energy per depth", step["fracture_energy_per_depth"]["value"], "J/m"],
            ["External work per depth", step["external_work_per_depth"]["value"], "J/m"],
            ["Complete", "yes" if complete else "no", None]]
    return rows


def _mesh_record(result, a):
    x = np.asarray(a["node_coordinates"], dtype=np.float64)
    tris = np.asarray(a["triangles"], dtype=np.int64)
    return {"nodes": b64(x, "f8"), "node_count": int(len(x)), "triangles": b64(tris, "u4"),
            "triangle_count": int(len(tris)),
            "boundary": {t: b64(np.asarray(e, dtype=int).reshape(-1, 2), "u4")
                         for t, e in sorted(result.mesh.boundary_edges.items())},
            "coordinates": ["x", "y"], "axisymmetric": False}


def record(result) -> dict:
    a = result.arrays()
    s = result.summary()
    _n, p = _entry(result.doc)
    stop = getattr(result, "studio_stop", None)
    factors = np.asarray(a["load_factor"], dtype=np.float64)
    count = len(factors)
    kept = kept_instants(count)
    last = count - 1
    damage = np.asarray(a["damage"], dtype=np.float64)
    u = np.asarray(a["displacement"], dtype=np.float64)
    u_size = np.hypot(u[..., 0], u[..., 1])
    u_scale = float(u_size.max()) if u_size.size else 0.0
    initial = np.asarray(a["initial_damage"], dtype=np.float64)
    stopped = s.get("stopped")
    note = (STOPPED.format(f=f"{stopped['at_load_factor']['value']:.6g}", of=f"{stopped['target']['value']:.6g}")
            if stopped else None)
    with_note = (lambda extra: {"note": f"{note}; {extra}" if extra else note}) if note else \
        (lambda extra: {"note": extra} if extra else {})
    fields = [{"name": "damage", "title": "d", "unit": "1", "where": "nodes", "values": b64(damage[last], "f4"),
               "scale": 1.0, "range": [0.0, 1.0], **with_note("0 intact, 1 broken")},
              {"name": "displacement", "title": "|u|", "unit": "m", "where": "nodes", "of_vector": "magnitude",
               "values": b64(u_size[last], "f4"), "scale": u_scale, **with_note(None)},
              {"name": "displacement_x", "title": "u_x", "unit": "m", "where": "nodes", "of_vector": "x",
               "values": b64(u[last, :, 0], "f4"), "scale": u_scale, **with_note(None)},
              {"name": "displacement_y", "title": "u_y", "unit": "m", "where": "nodes", "of_vector": "y",
               "values": b64(u[last, :, 1], "f4"), "scale": u_scale, **with_note(None)},
              {"name": "initial_damage", "title": "d₀", "unit": "1", "where": "nodes", "values": b64(initial, "f4"),
               "scale": 1.0, "range": [0.0, 1.0], **with_note("1 on the nodes the initial cracks hold, the same at every step")}]
    steps = s["steps"]
    complete = bool(s["complete"])
    rows = [boundary_rows(p, steps[k], float(factors[k])) for k in kept]
    values = [step_values(s, steps[k], complete, k, count) for k in kept]
    h = curve(result)
    history = {"title": h["title"], "unit": h["unit"], "x": {**h["x"], "at": [h["x"]["values"][k] for k in kept]},
               "series": h["series"]}
    warnings = [{"code": d["code"], "path": d["path"], "message": d["message"]}
                for d in s.get("diagnostics", []) if d["code"] == "W-RESOLUTION"]
    if stop is not None:
        warnings.append(dict(stop))
    path = {"points": [{"index": k + 1, "load_factor": float(factors[k])} for k in kept]}
    if len(kept) < count:
        path["of"] = count
    return {"mesh": _mesh_record(result, a),
            "fields": fields, "default_field": "damage",
            "vector": {"name": "displacement", "title": "u", "unit": "m", "interpolation": "p1",
                       "components": ["x", "y"], "values": b64(u[last], "f4")},
            "values": values[-1],
            "boundary": {"columns": list(COLUMNS), "rows": rows[-1], "depth": None,
                         "note": "Per metre of depth at the shown step: the displacement each name prescribes (λ times "
                                 "the document's value; blank where free) and the force it exerts on the body, positive "
                                 "along each axis. A (node, component) two names hold counts for the first name in "
                                 "prescribed_displacement; the other boundaries are traction-free or carry their "
                                 "traction. The peak load depends on length_scale."},
            "balance": None,
            "warnings": warnings,
            "path": path,
            "steps": {"fields": {"damage": [b64(damage[k], "f4") for k in kept]},
                      "vector": [b64(u[k], "f4") for k in kept], "boundary_rows": rows, "values": values},
            "history": history,
            "complete": complete,
            **({"stopped": stopped} if stopped else {})}
