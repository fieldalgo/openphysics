# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's species transport adapter (``physics2d_runs.ADAPTERS['species2d']``): ``species.transport2d``,
steady (study ``single``) and in time (TR-BDF2 at the study times), through the public simcase API (``Document``,
``species_transport2d_mesh``, ``solve_species_transport2d``), the same mesh and solve as ``simcase.run``; the solve
makes a ``flow`` block's corner split and flow solve, so the record's mesh is the solve's (split) mesh.

- Fields, at the nodes: the concentration of each species in the document's order (``concentration_<s>``, mol/m³;
  the first species is the default); steady only, each reaction's rate density (``reaction_rate_<i>``) and, when a
  reaction gives its enthalpy, the reaction heat (``heat_source_density``). These two are of the last state only, so a
  record in time leaves them out. With a ``flow`` block, the flow's pressure and its P2 velocity as the vector field
  (vertices, then the midpoints of ``mesh.edges``); the flow is solved once and steady, so it is the same at every
  instant. A constant ``advection_velocity`` is a value row.
- Boundary rows, one per (boundary, species), species in the document's order and boundaries sorted, named
  "left · A": the diffusive and the advective inflow from the summary's balance table (mol/s per metre of depth;
  in time mol per metre of depth over the whole run, because a state's own balance is that of the engine's last
  internal step, not of the output interval). A boundary without a condition has no diffusive inflow in the table:
  its cell reads "—" (zero diffusive flux).
- Values: per species the minimum concentration and the nodes below 0 (in time, at the instant), the closure and
  the production (the balance's), the largest cell Péclet number, steady the Newton iterations and the relative
  residual, in time the accepted and rejected steps (once, the run's); with a ``flow`` block the flow's reports
  (the net volume flow share, the largest |div u|·h/U), not gates.
- Warnings: the document's diagnostics of severity warning (``W-INFLOW-NO-INLET``) with code, path and message.
- In time, the shell's ``time`` and ``steps``: state 0 is the initial state and every state is at a study time; the
  record keeps the fields of at most ``MAX_FIELD_INSTANTS`` instants (all of them when there are no more, otherwise
  evenly spaced, the first and the last included). The history is each species' total amount Σ wᵢ cᵢ (mol per metre
  of depth; wᵢ the lumped nodal area, a third of each triangle's area at each of its vertices) at every study time.

``PROGRESS``: ``solve(document, meshed, progress)`` passes the shell's callback to the kind's solve, called after each
accepted step of a study in time with the time reached and the step counts; ``end_time`` gives the study's last time.

``check_extra`` estimates the triangles (4 A / h², A the domain's area) and the time: steady, seconds per triangle
(one thread, fitted on the shipped tube and channel); in time, the per-step cost times the requested intervals, the
fast end: the adaptive steps decide the time, which no estimate bounds before the run. ``bound`` refuses, after
meshing and before the solve, a run in time whose record would exceed the shell's size, at ``study.time.values``.
"""
from __future__ import annotations

import hashlib
import json

import numpy as np

import simcase
from simcase import Document

from .physics2d_runs import b64

ID = "species2d"
TITLE = "Species transport (diluted species, mass action)"
KIND = "species.transport2d"
TYPES = (KIND,)
#: Studio's bound on the mesh (the flow adapter's; the channel with its Stokes flow at 15,226 triangles solves in 13 s
#: with one thread)
MAX_TRIANGLES = 40_000
#: the most instants whose fields a record in time keeps (the Darcy adapter's rule)
MAX_FIELD_INSTANTS = 101
#: seconds to mesh and solve, one thread, SECONDS_FACTOR * triangles ** SECONDS_POWER (fitted 2026-12-23: the tube at
#: 1,882, 7,566 and 30,432 triangles, 0.19, 0.45 and about 4.9 s; the channel with its Stokes flow at 2,332, 6,863,
#: 9,750 and 15,226 triangles, 0.74, about 4.4, 6.5 and about 13 s)
SECONDS_FACTOR, SECONDS_POWER = 2.5e-6, 1.4
SECONDS_FACTOR_FLOW, SECONDS_POWER_FLOW = 6.5e-6, 1.5
#: a run in time: seconds per triangle and TR-BDF2 step, one thread (fitted 2026-12-23: the filling tube at 324 and
#: 1,882 triangles 8.1e-5 and 5.9e-5, the channel with its flow 1.1e-4); the fast end takes one step per study interval
SECONDS_PER_TRIANGLE_STEP = 8e-5
FIELD_UNIT = "mol/m³"
SEP = " · "
#: the shell's progress channel: ``solve`` takes ``progress`` and ``end_time`` gives the run's end
PROGRESS = True


def read(doc: dict) -> Document:
    d = Document.from_dict(doc)
    d.validate()
    return d


def mesh(document):
    return simcase.species_transport2d_mesh(document)


def triangles(meshed) -> int:
    return int(len(meshed[0].triangles))


def solve(document, meshed, progress=None):
    """The kind's solve on its mesh; ``progress(t, accepted, rejected)`` (optional, a study in time) is called after
    each accepted step, reading only."""
    return simcase.solve_species_transport2d(document, meshed, progress=progress)


def end_time(document):
    """The last study time (s) of a study in time; None when steady (for the shell's progress words)."""
    return float(_times(document)[-1]) if _transient(document) else None


def _entry(document):
    return next(iter(document.si["physics"].values()))


def _transient(document) -> bool:
    return document.si["study"].get("type") == "transient"


def _times(document) -> list:
    times = document.si["study"]["time"]
    return list(times["values"] if isinstance(times, dict) else times)


def estimated_triangles(document) -> int | None:
    size = (document.si.get("mesh") or {}).get("element_size")
    if not size:
        return None
    d = next(iter(document.si["geometry"]["components"].values()))["domain"]
    area = (float(d["xmax"]) - float(d["xmin"])) * (float(d["ymax"]) - float(d["ymin"]))     # SI: square metres
    return int(round(4 * area / float(size) ** 2))


def check_extra(document) -> dict:
    """The estimated triangle count and time (estimates, not refusals); in time the fast end, with what it means."""
    estimated = estimated_triangles(document)
    if estimated is None:
        return {}
    if _transient(document):
        intervals = max(len(_times(document)) - 1, 1)
        return {"estimated_triangles": estimated,
                "estimated_seconds": SECONDS_PER_TRIANGLE_STEP * estimated * intervals,
                "estimate_basis": "fast_end", "study_intervals": intervals,
                "time_stepping": _entry(document).get("time_stepping", "adaptive")}
    factor, power = ((SECONDS_FACTOR_FLOW, SECONDS_POWER_FLOW) if "flow" in _entry(document) else
                     (SECONDS_FACTOR, SECONDS_POWER))
    return {"estimated_triangles": estimated, "estimated_seconds": factor * float(estimated) ** power}


def kept_instants(count) -> list:
    """The instants whose fields the record keeps: all when there are at most MAX_FIELD_INSTANTS, otherwise evenly
    spaced indices, the first and the last included (the Darcy adapter's rule)."""
    if count <= MAX_FIELD_INSTANTS:
        return list(range(count))
    return sorted({int(round(i * (count - 1) / (MAX_FIELD_INSTANTS - 1))) for i in range(MAX_FIELD_INSTANTS)})


#: bytes of a record in time, before base64: per kept instant one float32 per species and vertex; the mesh once
#: (float64 vertices, uint32 triangles, the boundary edges and, with a flow block, the edges); the last instant's fields
#: again at the top level and, with a flow block, the pressure and the P2 velocity once. As JSON (measured on the
#: filling tube and the channel in time): the value rows of each kept instant and the top level (a base, a share per
#: species, more with a flow block), the boundary rows once (per pair), the history (per study time and species), each
#: field's and array's keys and digests, then the shell's run keys and the document
BYTES_PER_SPECIES_VERTEX = 4
MESH_BYTES_PER_VERTEX, MESH_BYTES_PER_TRIANGLE, MESH_BYTES_PER_EDGE, MESH_BYTES_PER_BOUNDARY_EDGE = 16, 12, 8, 8
FLOW_BYTES_PER_VERTEX, FLOW_BYTES_PER_P2_NODE = 4, 8
JSON_BYTES_PER_INSTANT, JSON_BYTES_PER_INSTANT_SPECIES, JSON_BYTES_PER_INSTANT_FLOW = 385, 200, 225
JSON_BYTES_PER_PAIR, JSON_BYTES_ROWS = 121, 620
JSON_BYTES_PER_TIME, JSON_BYTES_PER_TIME_SPECIES, JSON_BYTES_HISTORY = 26, 22, 200
JSON_BYTES_PER_FIELD, JSON_BYTES_PER_DIGEST, JSON_BYTES_PER_NAME, JSON_BYTES_FIXED = 110, 80, 40, 700
RECORD_MARGIN = 1.01


def record_bytes(vertices, triangles_, edges, species, instants, times, pairs, document_bytes=0, boundary_edges=0,
                 names=4) -> int:
    """The estimated size of a record in time (the route's whole record: base64 4/3, its JSON, a margin; measured
    within 2 % above the record on the page's filling tube at 2.5 and 1 mm and the channel with its flow in time at 1
    and 0.5 mm). ``edges`` is 0 without a flow block; ``boundary_edges`` counts each name's edges."""
    flow = 1 if edges else 0
    raw = (instants + 1) * BYTES_PER_SPECIES_VERTEX * species * vertices
    raw += MESH_BYTES_PER_VERTEX * vertices + MESH_BYTES_PER_TRIANGLE * triangles_ + MESH_BYTES_PER_EDGE * edges
    raw += MESH_BYTES_PER_BOUNDARY_EDGE * boundary_edges
    if flow:
        raw += FLOW_BYTES_PER_VERTEX * vertices + FLOW_BYTES_PER_P2_NODE * (vertices + edges)
    text = (JSON_BYTES_PER_INSTANT + JSON_BYTES_PER_INSTANT_SPECIES * species
            + JSON_BYTES_PER_INSTANT_FLOW * flow) * (instants + 1)
    text += JSON_BYTES_PER_PAIR * pairs + JSON_BYTES_ROWS
    text += (JSON_BYTES_PER_TIME + JSON_BYTES_PER_TIME_SPECIES * species) * times + JSON_BYTES_HISTORY
    text += JSON_BYTES_PER_FIELD * (species + 2 * flow) + JSON_BYTES_PER_DIGEST * (6 + 3 * flow)
    text += JSON_BYTES_PER_NAME * names + JSON_BYTES_FIXED
    return int((raw * 4 / 3 + text + document_bytes) * RECORD_MARGIN)


def record_size(document, region) -> int:
    """``record_bytes`` of a document in time on its region mesh."""
    p = _entry(document)
    times = len(_times(document))
    species = len(p["species"])
    return record_bytes(len(region.nodes), len(region.triangles), _edge_count(region) if "flow" in p else 0, species,
                        len(kept_instants(times)), times, species * len(region.boundary_edges),
                        len(json.dumps(document.data, default=float)),
                        sum(len(np.asarray(e).reshape(-1, 2)) for e in region.boundary_edges.values()),
                        len(region.boundary_edges))


def _edge_count(region_mesh) -> int:
    tris = np.asarray(region_mesh.triangles)[:, :3]
    pairs = np.sort(tris[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    return int(len(np.unique(pairs, axis=0)))


def bound(document, meshed):
    """A run in time whose record would exceed the shell's size is refused before the solve. The flow's corner split
    (made by the solve) adds at most a few triangles; the estimate's margin covers them."""
    if not _transient(document):
        return None
    from .physics2d_runs import RECORD_BYTES
    region = meshed[0]
    instants = len(kept_instants(len(_times(document))))
    species = len(_entry(document)["species"])
    size = record_size(document, region)
    if size <= RECORD_BYTES:
        return None
    return {"detail": f"the record of {instants} instants of {species} species on this mesh ({len(region.triangles)} "
                      f"triangles) would hold about {size / 1e6:.3g} MB; Studio keeps at most {RECORD_BYTES / 1e6:.3g} MB "
                      "(fewer study times or a coarser mesh); the document still runs in full, every instant kept, "
                      "from Python and the command line",
            "code": "E-MESH-COUNT", "path": "study.time.values"}


def digests(result) -> dict:
    """{name: SHA-256} of every array of ``result.arrays()`` (C order, native float64 or int)."""
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(result.arrays().items())}


#: the field export's table (``physics2d_export``), steady and in time: each species and each reaction its own array
#: (``rows``); in time the concentrations at every instant and the reaction rates at the last instant only
_MESH = {"node_coordinates": ("points", None, None), "triangles": ("cells", None, None),
         "triangle_regions": ("region", None, None), "edges": ("midpoints", None, None),
         "velocity": ("point", None, "vector"), "pressure": ("point", None, None)}


def _export_table(record) -> dict:
    if isinstance(record.get("time"), dict):
        return {**_MESH, "time": ("axis", None, None), "concentration": ("point", "time", "rows"),
                "reaction_rate_density": ("point", "last", "rows")}
    return {**_MESH, "concentration": ("point", None, "rows"), "reaction_rate_density": ("point", None, "rows"),
            "heat_source_density": ("point", None, None)}


EXPORT = {t: _export_table for t in TYPES}

def lumped_weights(nodes, tris) -> np.ndarray:
    """Each vertex's lumped area: a third of the area of each triangle at it (m² per metre of depth)."""
    x = np.asarray(nodes, dtype=np.float64)
    t = np.asarray(tris, dtype=np.int64)[:, :3]
    p = x[t]
    area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
                        - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    w = np.zeros(len(x))
    for k in range(3):
        np.add.at(w, t[:, k], area / 3.0)
    return w


def _mesh_record(result, a):
    x = np.asarray(a["node_coordinates"], dtype=np.float64)
    tris = np.asarray(a["triangles"], dtype=np.int64)
    out = {"nodes": b64(x, "f8"), "node_count": int(len(x)), "triangles": b64(tris, "u4"),
           "triangle_count": int(len(tris)),
           "boundary": {t: b64(np.asarray(e, dtype=int).reshape(-1, 2), "u4")
                        for t, e in sorted(result.mesh.boundary_edges.items())},
           "coordinates": ["x", "y"], "axisymmetric": False}
    if "edges" in a:
        out["edges"] = b64(a["edges"], "u4")
        out["edge_count"] = int(len(a["edges"]))
    return out


def _pairs(result, s):
    """[(boundary, species)]: species in the document's order, boundaries sorted (the mesh's names)."""
    tags = sorted(result.mesh.boundary_edges)
    return [(t, nm) for nm in s["species"] for t in tags]


def boundary_rows(result, s) -> list:
    """One row per (boundary, species): the summary's diffusive and advective inflow (None where the table has no
    entry: a boundary without a condition, zero diffusive flux)."""
    out = []
    for tag, nm in _pairs(result, s):
        table = s["balance"][nm]
        out.append({"name": f"{tag}{SEP}{nm}", "boundary": tag, "species": nm,
                    "diffusive_inflow": table["diffusive_inflow"].get(tag),
                    "advective_inflow": table["advective_inflow"].get(tag)})
    return out


def _flow_values(s) -> list:
    if "flow" not in s:
        return []
    f = s["flow"]
    return [["Flow", f"{f['model']}, solved once, steady, before the species ({f['split_corner_triangles']} corner "
                     "triangles split)", None],
            ["Flow: net volume flow, share of the largest boundary flow (a report)", f["net_volume_flow_share"], None],
            ["Flow: largest |div u|·h/U (a report)", f["maximum_divergence_ratio"], None]]


def _velocity_values(result) -> list:
    v = result.solver_arguments.get("advection_velocity")
    if result.flow is not None or v is None:
        return []
    return [["Advection velocity", f"({float(v[0]):.6g}, {float(v[1]):.6g}) m/s", None]]


def _balance_values(s) -> list:
    out = []
    unit = "mol/(m s)" if s["study"]["type"] == "single" else "mol/m"
    for nm in s["species"]:
        b = s["balance"][nm]
        out += [[f"Balance closure {nm}", b["closure"], unit], [f"Production {nm}", b["production"], unit]]
    return out


def _species_values(minimum, negative, species) -> list:
    out = []
    for nm in species:
        out += [[f"Minimum concentration {nm}", float(minimum[nm]), "mol/m^3"],
                [f"Nodes below 0, {nm}", int(negative[nm]), None]]
    return out


def _warnings(result) -> list:
    return [{"code": d.code, "path": d.path, "message": d.message} for d in result.doc.diagnostics
            if d.severity == "warning"]


def _scale(c) -> float:
    return float(np.abs(c).max()) if np.size(c) else 0.0


def _flow_parts(result, a):
    """The pressure field and the vector of a flow block (None, None without one)."""
    if result.flow is None:
        return None, None
    pressure = np.asarray(a["pressure"], dtype=np.float64)
    field = {"name": "pressure", "title": "p", "unit": "Pa", "where": "nodes", "values": b64(pressure, "f4"),
             "scale": _scale(pressure),
             "note": "the flow's pressure, solved once and steady before the species"}
    vector = {"name": "velocity", "title": "u", "unit": "m/s", "interpolation": "p2", "components": ["x", "y"],
              "values": b64(a["velocity"], "f4")}
    return field, vector


COLUMNS_STEADY = [{"key": "diffusive_inflow", "title": "diffusive inflow, per depth", "unit": "mol/(m s)"},
                  {"key": "advective_inflow", "title": "advective inflow, per depth", "unit": "mol/(m s)"}]
COLUMNS_TRANSIENT = [{"key": "diffusive_inflow", "title": "diffusive inflow over the whole run, per depth", "unit": "mol/m"},
                     {"key": "advective_inflow", "title": "advective inflow over the whole run, per depth", "unit": "mol/m"}]


def reaction_title(rx: dict) -> str:
    """A reaction's words from its stoichiometry: "A → B", "2 A + B ⇌ C" (⇌ when it has a reverse rate)."""
    def side(sign):
        return " + ".join(f"{abs(c):g} {nm}" if abs(c) != 1 else nm
                          for nm, c in rx.get("stoichiometry", {}).items() if c * sign > 0) or "∅"
    arrow = "⇌" if any(k in rx for k in ("reverse_rate_constant", "reverse_arrhenius")) else "→"
    return f"{side(-1)} {arrow} {side(1)}"


def record(result) -> dict:
    if result.transient:
        return transient_record(result)
    a = result.arrays()
    s = result.summary()
    species = s["species"]
    conc = np.asarray(a["concentration"], dtype=np.float64)                  # (S, N)
    scale = _scale(conc)
    fields = [{"name": f"concentration_{nm}", "title": f"c {nm}", "unit": FIELD_UNIT, "where": "nodes",
               "values": b64(conc[i], "f4"), "scale": scale} for i, nm in enumerate(species)]
    rates = np.asarray(a["reaction_rate_density"], dtype=np.float64)
    reactions = _entry(result.doc).get("reactions", [])
    for i in range(len(rates)):
        words = reaction_title(reactions[i]) if i < len(reactions) else f"reactions[{i}]"
        fields.append({"name": f"reaction_rate_{i}", "title": f"rate of {words}", "unit": "mol/(m³ s)",
                       "where": "nodes", "values": b64(rates[i], "f4"), "scale": _scale(rates[i])})
    if "heat_source_density" in a:
        heat = np.asarray(a["heat_source_density"], dtype=np.float64)
        fields.append({"name": "heat_source_density", "title": "reaction heat", "unit": "W/m³", "where": "nodes",
                       "values": b64(heat, "f4"), "scale": _scale(heat)})
    pressure, vector = _flow_parts(result, a)
    if pressure is not None:
        fields.append(pressure)
    study = s["study"]
    values = [["Engine", s["engine"], None],
              ["Mesh", f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles (P1)", None],
              ["Study", "steady", None], ["Stabilization", s["stabilization"], None],
              *_velocity_values(result),
              ["Newton iterations", study["newton_iterations"], None],
              ["Relative residual (scaled)", study["relative_residual"], None],
              ["Largest cell Péclet number", s["maximum_cell_peclet_number"], None],
              *_species_values({nm: v["value"] for nm, v in s["minimum_concentration"].items()},
                               s["negative_node_count"], species),
              *_balance_values(s), *_flow_values(s)]
    return {"mesh": _mesh_record(result, a), "fields": fields, "default_field": f"concentration_{species[0]}",
            "vector": vector, "values": values,
            "boundary": {"columns": COLUMNS_STEADY, "rows": boundary_rows(result, s), "depth": None,
                         "note": "Per metre of depth, inward positive, from the engine's balance of each species; one "
                                 "row per boundary and species. — : the boundary has no condition for that species, "
                                 "so its diffusive flux is zero."},
            "balance": None, "warnings": _warnings(result), "history": None}


def transient_record(result) -> dict:
    a = result.arrays()
    s = result.summary()
    species = s["species"]
    states = result.solved.states
    times = np.asarray(a["time"], dtype=np.float64)
    conc = np.asarray(a["concentration"], dtype=np.float64)                  # (K, S, N): state 0 the initial
    kept = kept_instants(len(times))
    last = len(times) - 1
    scale = _scale(conc)
    fields = [{"name": f"concentration_{nm}", "title": f"c {nm}", "unit": FIELD_UNIT, "where": "nodes",
               "values": b64(conc[last, i], "f4"), "scale": scale} for i, nm in enumerate(species)]
    steps_fields = {f"concentration_{nm}": [b64(conc[k, i], "f4") for k in kept] for i, nm in enumerate(species)}
    pressure, vector = _flow_parts(result, a)
    if pressure is not None:
        fields.append(pressure)
    study = s["study"]
    note = (f"Instants shown: all {len(times)}" if len(kept) == len(times) else
            f"Instants shown: {len(kept)} of {len(times)}, evenly spaced (the history has every instant)")

    def values_at(k):
        st = states[k]
        return [["Engine", s["engine"], None],
                ["Mesh", f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles (P1)", None],
                ["Study", f"in time, TR-BDF2, {study['time_stepping']} steps", None],
                ["Stabilization", s["stabilization"], None], *_velocity_values(result),
                ["Steps accepted (the run's)", study["accepted_steps"], None],
                ["Steps rejected (the run's)", study["rejected_steps"], None],
                ["Largest cell Péclet number", float(st.maximum_cell_peclet_number), None],
                *_species_values(st.minimum_concentration, st.negative_node_count, species),
                *_balance_values(s), *_flow_values(s), ["Instants", note, None]]

    values = [values_at(k) for k in kept]
    w = lumped_weights(a["node_coordinates"], a["triangles"])
    amounts = conc @ w                                                        # (K, S): Σ wᵢ cᵢ, mol per m
    time = {"values": [float(times[k]) for k in kept], "unit": "s", "of": len(times)}
    if len(kept) < len(times):
        time["note"] = (f"fields, boundary rows and values kept at {len(kept)} of {len(times)} instants (evenly "
                        "spaced); the Over time history has every instant")
    return {"mesh": _mesh_record(result, a), "fields": fields, "default_field": f"concentration_{species[0]}",
            "vector": vector, "values": values[-1],
            "boundary": {"columns": COLUMNS_TRANSIENT, "rows": boundary_rows(result, s), "depth": None,
                         "note": "Per metre of depth, inward positive, over the whole run (the same at every "
                                 "instant: the engine sums its balance over the run's steps); one row per boundary "
                                 "and species. — : the boundary has no condition for that species, so its diffusive "
                                 "flux is zero."},
            "balance": None, "warnings": _warnings(result),
            "time": time,
            "steps": {"fields": steps_fields, "values": values},
            "history": {"title": "Amount of each species in the domain, Σ wᵢ cᵢ (lumped nodal areas), per metre of "
                                 "depth", "unit": "mol/m",
                        "x": {"values": [float(t) for t in times], "unit": "s"},
                        "series": [{"name": nm, "values": [float(v) for v in amounts[:, i]]}
                                   for i, nm in enumerate(species)]}}
