# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's phase-change adapter (``physics2d_runs.ADAPTERS['phase_change2d']``): ``thermal.phase_change2d``
on a rectangle through the public simcase API (``Document``, ``phase_change2d_mesh``, ``solve_phase_change2d``), the
same mesh and solve as ``simcase.run``. The region form (geometry components with several materials) runs from Python
and the command line; the page refuses it by name.

The record has the shell's ``time`` and ``steps``. Its instants are every study time (time[0] is the initial
temperature): all of them up to ``MAX_FIELD_INSTANTS``, otherwise that many evenly spaced, the first and the last
included. At each kept instant:

- the temperature (K, at the nodes; the default field) and the liquid fraction f (at the nodes, 0 to 1);
- the heat flux, one vector per triangle (``p0``: −grad of the Kirchhoff interpolant, as the engine gives it), with
  |q|, q_x and q_y computed from it (``of_vector``);
- per side, the sum over the side's nodes of the engine's reaction heat rate and, when the run has them, the outward
  prescribed and convective heat rates (W/m). These belong to the step that ends at the instant (the engine's
  ``time[1:]`` axis): instant k shows step k − 1, and the first instant shows none ("—"). A corner node belongs to
  two sides and counts in both; the note beside the table says so;
- the values: the temperature range, the stored, latent and sensible heat, the melted area and the melted length
  (the engine's definition), the step's heat-rate imbalance and Newton iterations (from the second instant), and,
  once per run, the summary's largest relative step imbalance and largest share of nodes that changed phase within
  one step.

The record names the melt front as an isoline: the liquid fraction at 0.5, which the page computes from f at the
shown instant. The history is the melted length against time, every instant, with the engine's caveat. Warnings: the
summary's ``W-PHASE-STEP``. ``volumetric_enthalpy`` is not in the record (it stays in ``fields.npz``).

``check_extra``: the triangles (2 nx ny, exactly) and the solve time as a range, (``SECONDS_PER_STEP`` +
``SECONDS_PER_TRIANGLE_STEP`` times triangles) times steps at the low and the high end, labelled as estimates; ``estimated_seconds`` is the slow end (the page asks
before a run above two minutes). ``bound`` refuses, after meshing and before the solve, a run whose record would
exceed the shell's size, at ``study.time.values``.
"""
from __future__ import annotations

import hashlib
import math

import numpy as np

import simcase
from simcase import Document, DocumentError

from .physics2d_runs import b64

ID = "phase_change2d"
TITLE = "Phase change (melting and freezing)"
PHYSICS = "thermal.phase_change2d"
TYPES = (PHYSICS,)
#: Studio's bound on the mesh: 100 x 100 cells (20,000 triangles) take about 0.2 s a step with one thread
MAX_TRIANGLES = 20_000
#: the most instants whose fields a record keeps (the porous adapter's rule)
MAX_FIELD_INSTANTS = 101
#: seconds per time step, a part per step and a part per triangle and step, one thread: the low and the high end of
#: the estimate (fitted 2026-12-23 on the shipped strip, 800 steps, at 800 and 3,200 triangles, 2.2 and 5.0 s, and the
#: heated square, 100 steps, at 800 and 3,200 triangles, 0.52 and 1.5 s; the high end keeps the 1.05e-5 per triangle
#: and step measured on heated squares up to 100 x 100 cells; Newton iterations per step vary with the front)
SECONDS_PER_STEP = (1.5e-3, 2e-3)
SECONDS_PER_TRIANGLE_STEP = (1.4e-6, 1.05e-5)
SIDES = ("left", "right", "bottom", "top")
FRONT = {"field": "liquid_fraction", "value": 0.5, "title": "melt front"}
REGION_FORM = ("The 2D physics page runs the rectangle form of thermal.phase_change2d (geometry.domain with "
               "mesh.subdivision_count); a region document (geometry components with materials) runs from Python and "
               "the command line")


def _region_form(tree) -> bool:
    """A version 1 component with a background material or features is the kind's region form."""
    components = (tree.get("geometry") or {}).get("components") if isinstance(tree, dict) else None
    return isinstance(components, dict) and any(
        isinstance(c, dict) and ((c.get("background") or {}).get("material") or c.get("features"))
        for c in components.values())


def read(doc: dict) -> Document:
    d = Document.from_dict(doc)
    d.validate()
    if _region_form(doc):
        raise DocumentError(REGION_FORM, path="geometry", code="E-CONTRACT")
    return d


def mesh(document):
    return simcase.phase_change2d_mesh(document)


def triangles(meshed) -> int:
    return int(len(meshed[0].triangles))


def solve(document, meshed):
    return simcase.solve_phase_change2d(document, meshed)


def _entry(document):
    return next(iter(document.si["physics"].values()))


def _times(document) -> list:
    return list(document.si["study"]["time"])


def check_extra(document) -> dict:
    """The triangles (exact) and the solve time as a range (estimates, not refusals)."""
    nx, ny = (int(v) for v in document.si["mesh"]["subdivision_count"])
    count = 2 * nx * ny
    steps = max(len(_times(document)) - 1, 1)
    low, high = ((a + b * count) * steps for a, b in zip(SECONDS_PER_STEP, SECONDS_PER_TRIANGLE_STEP))
    return {"estimated_triangles": count, "estimated_seconds": high, "estimated_seconds_low": low}


def kept_instants(count) -> list:
    """The instants whose fields the record keeps: all when there are at most MAX_FIELD_INSTANTS, otherwise evenly
    spaced indices, the first and the last included (the porous adapter's rule)."""
    if count <= MAX_FIELD_INSTANTS:
        return list(range(count))
    return sorted({int(round(i * (count - 1) / (MAX_FIELD_INSTANTS - 1))) for i in range(MAX_FIELD_INSTANTS)})


def _b64_chars(raw_bytes) -> int:
    return 4 * math.ceil(raw_bytes / 3) + 3          # the string, its quotes and a comma


#: the record's JSON beside its arrays and its document, measured on the shipped strip and on heated squares (bytes):
#: once per record, per kept instant (the value rows and the four side rows with one rate column; each further column
#: adds to the four rows), and per study time (the history's time and melted length)
JSON_BYTES_FIXED, JSON_BYTES_PER_INSTANT, JSON_BYTES_PER_COLUMN, JSON_BYTES_PER_TIME = 1_500, 1_050, 125, 34
RECORD_MARGIN = 1.005


def record_bytes(vertices, triangles_, boundary_edges, instants, times, columns=1, document_chars=0) -> int:
    """The estimated size of a record: its base64 arrays exactly (per kept instant T and f per vertex and the flux per
    triangle; the mesh once; the last instant again at the top level), its document and its JSON rows, with a small
    margin."""
    per_instant = 2 * _b64_chars(4 * vertices) + _b64_chars(8 * triangles_)
    size = instants * per_instant
    size += _b64_chars(16 * vertices) + _b64_chars(12 * triangles_) + sum(_b64_chars(8 * e) for e in boundary_edges)
    size += 2 * _b64_chars(4 * vertices) + 4 * _b64_chars(4 * triangles_) + _b64_chars(8 * triangles_)
    size += JSON_BYTES_FIXED + document_chars
    size += (JSON_BYTES_PER_INSTANT + JSON_BYTES_PER_COLUMN * (columns - 1)) * instants + JSON_BYTES_PER_TIME * times
    return int(size * RECORD_MARGIN)


def document_chars(document) -> int:
    """The document's length in the record (compact JSON, as the shell measures the record)."""
    import json
    return len(json.dumps(document.data, separators=(",", ":"), default=float))


def rate_columns(document) -> int:
    """The rate columns of the side table: the reaction, and the outward prescribed (an inward flux) and convective
    rates, which the engine gives both when the document has a flux or a convection."""
    p = _entry(document)
    return 3 if p.get("inward_heat_flux") or p.get("convection") else 1


def bound(document, meshed):
    """A run whose record would exceed the shell's size is refused before the solve."""
    from .physics2d_runs import RECORD_BYTES
    region = meshed[0]
    times = len(_times(document))
    instants = len(kept_instants(times))
    edges = [len(np.asarray(e).reshape(-1, 2)) for e in region.boundary_edges.values()]
    size = record_bytes(len(region.nodes), len(region.triangles), edges, instants, times, rate_columns(document),
                        document_chars(document))
    if size <= RECORD_BYTES:
        return None
    return {"detail": f"the record of {instants} instants on this mesh ({len(region.triangles)} triangles) would hold "
                      f"about {size / 1e6:.3g} MB; Studio keeps at most {RECORD_BYTES / 1e6:.3g} MB (fewer study times "
                      "or a coarser mesh); the document still runs in full from Python and the command line",
            "code": "E-MESH-COUNT", "path": "study.time.values"}


def digests(result) -> dict:
    """{name: SHA-256} of every array of ``result.arrays()`` (C order, native float64 or int)."""
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(result.arrays().items())}


#: the field export's table (``physics2d_export``): every array at every instant, or after the first (the heat rates
#: of a step); the domain values in the CSV domain table
_TIMED = ("temperature", "liquid_fraction", "volumetric_enthalpy", "generated_heat_rate_per_depth")
_STEPPED = ("reaction_heat_rate_per_depth", "residual_heat_rate_per_depth", "heat_storage_rate_per_depth",
            "outward_prescribed_heat_rate_per_depth", "outward_convective_heat_rate_per_depth")
_DOMAIN = ("stored_heat_per_depth", "latent_heat_per_depth", "sensible_heat_per_depth", "melted_area", "melted_length")
EXPORT = {t: {"node_coordinates": ("points", None, None), "triangles": ("cells", None, None),
              "triangle_regions": ("region", None, None), "time": ("axis", None, None),
              **{n: ("point", "time", None) for n in _TIMED}, **{n: ("point", "time[1:]", None) for n in _STEPPED},
              "heat_flux": ("cell", "time", "vector"), **{n: ("domain", "time", None) for n in _DOMAIN},
              "heat_rate_imbalance_per_depth": ("domain", "time[1:]", None), "iteration_count": ("domain", "time[1:]", None)}
          for t in TYPES}

RATE_COLUMNS = (("reaction", "reaction_heat_rate_per_depth", "heat rate in through the held temperature, per depth"),
                ("outward_prescribed", "outward_prescribed_heat_rate_per_depth",
                 "outward heat rate of the prescribed flux, per depth"),
                ("outward_convective", "outward_convective_heat_rate_per_depth",
                 "outward convective heat rate, per depth"))


def side_rows(arrays, side_nodes, k) -> list:
    """The side rows at instant k: each rate summed over the side's nodes at the step that ends at the instant
    (``time[1:]`` index k − 1); None at the first instant, which ends no step."""
    out = []
    for side in SIDES:
        row = {"name": side}
        for key, name, _title in RATE_COLUMNS:
            if name in arrays:
                row[key] = None if k == 0 else float(np.sum(arrays[name][k - 1][side_nodes[side]]))
        out.append(row)
    return out


def _melting(summary) -> str:
    pc = summary["regions"]["domain"]["phase_change"]
    if pc["isothermal"]:
        return f"isothermal at {pc['solidus_temperature']['value']:.6g} K"
    return f"mushy from {pc['solidus_temperature']['value']:.6g} K to {pc['liquidus_temperature']['value']:.6g} K"


def values_at(a, s, k, kept_note) -> list:
    """The value rows at instant k: the arrays' numbers at the instant (the step's from the second instant on) and the
    summary's run-wide numbers."""
    T = a["temperature"][k]
    step = k >= 1
    return [["Engine", s["engine"], None],
            ["Mesh", f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles", None],
            ["Mass", s["mass"], None],
            ["Melting", _melting(s), None],
            ["Temperature minimum", float(T.min()), "K"],
            ["Temperature maximum", float(T.max()), "K"],
            ["Stored heat per depth", float(a["stored_heat_per_depth"][k]), "J/m"],
            ["Latent heat per depth", float(a["latent_heat_per_depth"][k]), "J/m"],
            ["Sensible heat per depth", float(a["sensible_heat_per_depth"][k]), "J/m"],
            ["Melted area", float(a["melted_area"][k]), "m²"],
            ["Melted length (melted area / height)", float(a["melted_length"][k]), "m"],
            ["Heat-rate imbalance of the step to this instant, per depth",
             float(a["heat_rate_imbalance_per_depth"][k - 1]) if step else None, "W/m"],
            ["Newton iterations of the step to this instant", int(a["iteration_count"][k - 1]) if step else None, None],
            ["Largest relative step imbalance (run)", float(s["energy"]["largest_relative_step_imbalance"]), None],
            ["Largest share of nodes changing phase within one step (run)", float(s["phase_step"]["largest_share"]),
             None],
            ["Instants", kept_note, None]]


def _shared_corners(side_nodes) -> list:
    return [(a, b) for i, a in enumerate(SIDES) for b in SIDES[i + 1:]
            if set(side_nodes[a].tolist()) & set(side_nodes[b].tolist())]


def record(result) -> dict:
    a = result.arrays()
    s = result.summary()
    x = np.asarray(a["node_coordinates"], dtype=np.float64)
    tris = np.asarray(a["triangles"], dtype=np.int64)
    times = np.asarray(a["time"], dtype=np.float64)
    T = np.asarray(a["temperature"], dtype=np.float64)
    f = np.asarray(a["liquid_fraction"], dtype=np.float64)
    q = np.asarray(a["heat_flux"], dtype=np.float64)
    count = len(times)
    kept = kept_instants(count)
    last = count - 1
    size = np.hypot(q[..., 0], q[..., 1])
    q_scale = float(size.max()) if size.size else 0.0
    t_scale = float(np.abs(T).max()) if T.size else 0.0
    side_nodes = {side: np.asarray(result.mesh.boundary[side], dtype=int) for side in SIDES}
    fields = [{"name": "temperature", "title": "T", "unit": "K", "where": "nodes", "values": b64(T[last], "f4"),
               "scale": t_scale},
              {"name": "liquid_fraction", "title": "f", "unit": "", "where": "nodes", "values": b64(f[last], "f4"),
               "scale": 1.0, "range": [0.0, 1.0], "note": "the liquid fraction, 0 solid to 1 liquid"},
              {"name": "heat_flux", "title": "|q|", "unit": "W/m²", "where": "triangles", "of_vector": "magnitude",
               "values": b64(size[last], "f4"), "scale": q_scale},
              {"name": "heat_flux_x", "title": "q_x", "unit": "W/m²", "where": "triangles", "of_vector": "x",
               "values": b64(q[last, :, 0], "f4"), "scale": q_scale},
              {"name": "heat_flux_y", "title": "q_y", "unit": "W/m²", "where": "triangles", "of_vector": "y",
               "values": b64(q[last, :, 1], "f4"), "scale": q_scale}]
    steps_fields = {"temperature": [b64(T[k], "f4") for k in kept],
                    "liquid_fraction": [b64(f[k], "f4") for k in kept]}
    note = (f"Instants shown: all {count}" if len(kept) == count else
            f"Instants shown: {len(kept)} of {count}, evenly spaced (the history has every instant)")
    rows = [side_rows(a, side_nodes, k) for k in kept]
    values = [values_at(a, s, k, note) for k in kept]
    columns = [{"key": key, "title": title, "unit": "W/m"} for key, name, title in RATE_COLUMNS if name in a]
    shared = _shared_corners(side_nodes)
    table_note = ("Per metre of depth, summed over each side's nodes, for the step that ends at the shown instant (the "
                  "first instant ends no step: —). The held temperature's rate is positive into the body; the other "
                  "two are outward positive. Sides without a condition are insulated.")
    if shared:
        table_note += (" A corner node belongs to two sides and counts in both (" + ", ".join(f"{p} and {r}" for p, r in
                                                                                           shared)
                       + "), so the sides do not add up to the whole boundary.")
    warnings = [{"code": d["code"], "path": d.get("path"), "message": d["message"]}
                for d in s.get("diagnostics") or [] if d.get("code") == "W-PHASE-STEP"]
    time = {"values": [float(times[k]) for k in kept], "unit": "s", "of": count}
    if len(kept) < count:
        time["note"] = (f"fields, boundary rows and values kept at {len(kept)} of {count} instants (evenly spaced); "
                        "the Over time history has every instant")
    return {"mesh": {"nodes": b64(x, "f8"), "node_count": int(len(x)), "triangles": b64(tris, "u4"),
                     "triangle_count": int(len(tris)),
                     "boundary": {t: b64(np.asarray(e, dtype=int).reshape(-1, 2), "u4")
                                  for t, e in sorted(result.mesh.boundary_edges.items())},
                     "coordinates": ["x", "y"], "axisymmetric": False},
            "fields": fields, "default_field": "temperature",
            "vector": {"name": "heat_flux", "title": "q", "unit": "W/m²", "interpolation": "p0",
                       "components": ["x", "y"], "values": b64(q[last], "f4")},
            "isolines": [dict(FRONT)],
            "values": values[-1],
            "boundary": {"columns": columns, "rows": rows[-1], "depth": None, "note": table_note},
            "balance": None,
            "warnings": warnings,
            "time": time,
            "steps": {"fields": steps_fields, "vector": [b64(q[k], "f4") for k in kept],
                      "boundary_rows": rows, "values": values},
            "history": {"title": "Melted length (melted area / height): the front's position along x only for a "
                                 "straight front parallel to the y sides, a mean elsewhere", "unit": "m",
                        "x": {"values": [float(t) for t in times], "unit": "s"},
                        "series": [{"name": "melted length", "values": [float(v) for v in a["melted_length"]]}]}}
