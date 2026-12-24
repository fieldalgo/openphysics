# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's variably saturated flow adapter (``physics2d_runs.ADAPTERS['richards2d']``):
``flow.richards2d`` (the Richards equation in pressure head, per metre of depth) through the public simcase API
(``Document``, ``richards2d_mesh``, ``solve_richards2d``): the same mesh and solve as ``simcase.run``, the resolution
check's second solve included.

- Fields at the nodes: the pressure head (m), the water content and the degree of saturation (θ/θs); per triangle the
  Darcy velocity (``darcy_velocity``, P0, the shell's vector field) and its |q|, q_x, q_y (computed from the vector).
- Per boundary name with a condition, at every instant: its condition, the step's outward flow rate and the cumulative
  inflow (m² per metre of depth, positive entering), the seepage face's active node count; the kind's
  ``I-RICHARDS-FRONT-NOT-JUDGED`` words in the same row as the inflow of each name that takes water in.
- Values at every instant: the stored water (``fluid_volume_per_depth``) and its change since t₀ (with the same words
  beside it), one balance line ("inflow I m², stored-water change ΔW m², residual r of the step scale") whose
  residuals are the summary's ``fluid_balance_residual`` and ``fluid_balance_step_residual``, the seepage, the front
  note and the resolution check's block (coarse, refined, change with the kind's meaning sentence, the kind's verdict,
  or "not applicable" with the kind's reason).
- The history: the cumulative inflow per name and the stored water against time.
- Fields are kept at evenly spaced instants (``steps.fields_at``) when all do not fit the shell's 8 MB record; rows,
  values and the balance at every instant. ``bound`` refuses before the solve only a mesh whose one instant does not
  fit, and a resolution check whose refined mesh would exceed the page's triangle bound. ``read`` refuses, before
  meshing and at the type row, a document with ``atmospheric_boundary`` or ``water_level_elevation`` (``NOT_SHOWN``):
  those conditions run from the command line and Python; the page does not show them yet.
- ``EXPORT``: the field export's table (``physics2d_export``): every array of the run at full precision, at every
  instant, as VTU or CSV.
- ``check_extra``: the estimated triangles and time (the dated bound note of the page's registration), counting the
  resolution check's second solve when the kind can make it.
"""
from __future__ import annotations

import hashlib
import math

import numpy as np

import simcase
from simcase import Document, DocumentError

from .physics2d_runs import b64

ID = "richards2d"
TITLE = "Variably saturated flow (Richards)"
TYPE = "flow.richards2d"
TYPES = (TYPE,)
#: Studio's bound (the bound note, 2026-12-23): one instant of fields on 50,000 triangles is about 4 MB, half the
#: shell's record; measured 1.15 s per step on the 48,144-triangle region mesh and 1.93 s on 57,600 rectangle triangles
MAX_TRIANGLES = 50_000
#: the time fit (one thread): 0.3 s + S T 2.5e-5 max(1, T / 25,000)^0.75, above every measured run
SECONDS_BASE, SECONDS_PER_TRIANGLE_STEP, SECONDS_KNEE, SECONDS_POWER = 0.3, 2.5e-5, 25_000, 0.75
STEADY_STEPS = 10
#: the resolution check (amendment 1, A2): the run with the check costs 9 times the run (the larger of the two measured
#: documents: 8.97 on the region document at 0.05 m; the example solves once), its refined mesh 4.1 times the
#: triangles (3.97 to 4.03 measured) and its steps twice
RESOLUTION_TIME_FACTOR, RESOLUTION_TRIANGLE_FACTOR, RESOLUTION_STEP_FACTOR = 9.0, 4.1, 2
#: base64 bytes of the record: per kept instant (three nodal fields, the P0 velocity), the mesh once, the last
#: instant again at the top level (with |q|, q_x, q_y); the rows of one instant as JSON
B64_PER_NODE, B64_PER_TRIANGLE = 16.0, 32.0 / 3.0
MESH_PER_NODE, MESH_PER_TRIANGLE = 64.0 / 3.0, 16.0
TOP_PER_NODE, TOP_PER_TRIANGLE = 16.0, 80.0 / 3.0
#: post hoc (the record test, before the review): the prototype rows of the bound note lacked the kind's front note in
#: the rows; the shipped records measured up to 2,743 bytes per instant and 427 per name, so 1,200 and 300 became
#: 2,000 and 600
JSON_PER_INSTANT, JSON_PER_NAME, RECORD_MARGIN = 2000, 600, 1.02
CONDITIONS = ("rainfall_rate", "inward_volumetric_flux", "prescribed_pressure_head", "seepage_face", "free_drainage")
CONDITION_WORDS = {"rainfall_rate": "rain", "inward_volumetric_flux": "inward flux",
                   "prescribed_pressure_head": "prescribed head", "seepage_face": "seepage face",
                   "free_drainage": "free drainage"}
REFUSED_ELSEWHERE = "; the document still runs in full from Python and the command line"
#: the kind's conditions the page does not show yet: a document with either key in its physics entry is refused at
#: the type row before meshing (nothing solved, nothing recorded); the page's words carry the same sentence (EN, KO)
NOT_SHOWN_KEYS = ("atmospheric_boundary", "water_level_elevation")
NOT_SHOWN = ("This document has an atmospheric boundary (atmospheric_boundary) or a water level "
             "(water_level_elevation): these conditions run from the command line and Python (simcase.run); "
             "Studio's 2D page does not show them yet.")


def read(doc: dict) -> Document:
    name, e = next(iter(doc["physics"].items()))
    held = [k for k in NOT_SHOWN_KEYS if k in e]
    if held:
        raise DocumentError(NOT_SHOWN, path=f"physics.{name}.{held[0]}", code="E-CONTRACT")
    d = Document.from_dict(doc)
    d.validate()
    return d


def mesh(document):
    return simcase.richards2d_mesh(document)


def triangles(meshed) -> int:
    return int(len(meshed[0].triangles))


def solve(document, meshed):
    return simcase.solve_richards2d(document, meshed)


def _entry(document):
    name, e = next(iter(document.si["physics"].items()))
    return name, e


def _steady(document) -> bool:
    return document.si["study"]["type"] == "single"


def _steps(document) -> int:
    return STEADY_STEPS if _steady(document) else max(len(document.si["study"]["time"]) - 1, 1)


def check_applies(document) -> bool:
    """Whether the kind can make the resolution check's second solve: ``resolution_check`` set and a prescribed-head
    name (the kind compares only those), not a steady study with one head name and no drainage or seepage (the kind's
    rules; it may still find no inflow there after the first solve and solve once)."""
    _name, e = _entry(document)
    if not e.get("resolution_check"):
        return False
    heads = e.get("prescribed_pressure_head") or {}
    if not heads:
        return False
    if _steady(document) and len(heads) == 1 and not e.get("free_drainage") and not e.get("seepage_face"):
        return False
    return True


def estimated_triangles(document) -> int | None:
    m = document.si.get("mesh") or {}
    if m.get("subdivision_count"):
        nx, ny = (int(v) for v in m["subdivision_count"])
        return 2 * nx * ny
    size = m.get("element_size")
    if not size:
        return None
    geometry = document.si["geometry"]
    components = geometry.get("components")
    d = next(iter(components.values()))["domain"] if components else geometry["domain"]
    area = (float(d["xmax"]) - float(d["xmin"])) * (float(d["ymax"]) - float(d["ymin"]))
    return int(round(4 * area / float(size) ** 2))


def seconds_for(count, steps) -> float:
    return SECONDS_BASE + steps * count * SECONDS_PER_TRIANGLE_STEP * max(1.0, count / SECONDS_KNEE) ** SECONDS_POWER


def check_extra(document) -> dict:
    """The estimated triangles and time (estimates, not refusals), with the resolution check's cost."""
    estimated = estimated_triangles(document)
    if estimated is None:
        return {}
    once = seconds_for(estimated, _steps(document))
    _name, e = _entry(document)
    out = {"estimated_triangles": estimated, "estimated_seconds": once}
    if e.get("resolution_check"):
        applies = check_applies(document)
        out["resolution_check"] = {"applies": applies, "factor": RESOLUTION_TIME_FACTOR if applies else 1.0,
                                   "single_seconds": once,
                                   "refined_triangles": int(math.ceil(RESOLUTION_TRIANGLE_FACTOR * estimated))}
        if applies:
            out["estimated_seconds"] = RESOLUTION_TIME_FACTOR * once
    return out


def kept_instants(count, per_instant, fixed, budget) -> list:
    """Every instant when all fit; else as many evenly spaced instants (the first and the last) as fit; [] when one
    does not."""
    room = int((budget - fixed) // per_instant) if budget > fixed else 0
    if room >= count:
        return list(range(count))
    if room < 1:
        return []
    if room == 1:
        return [count - 1]
    return sorted({int(round(i * (count - 1) / (room - 1))) for i in range(room)})


def record_layout(nodes, count_triangles, instants, names):
    """(bytes of one kept instant's fields, bytes the record holds whatever is kept), with the margin."""
    per = (B64_PER_NODE * nodes + B64_PER_TRIANGLE * count_triangles) * RECORD_MARGIN
    fixed = ((MESH_PER_NODE + TOP_PER_NODE) * nodes + (MESH_PER_TRIANGLE + TOP_PER_TRIANGLE) * count_triangles
             + (JSON_PER_INSTANT + JSON_PER_NAME * names) * instants) * RECORD_MARGIN
    return per, fixed


def _names(document) -> list:
    _name, e = _entry(document)
    out = []
    for key in CONDITIONS:
        for t in (e.get(key) or {}) if key not in ("seepage_face", "free_drainage") else (e.get(key) or []):
            if t not in out:
                out.append(t)
    return out


def bound(document, meshed):
    """Before the solve: the resolution check's refined mesh against the page's triangle bound, and a record whose
    one instant of fields does not fit the shell's size (fields are thinned before that)."""
    from .physics2d_runs import RECORD_BYTES
    name, _e = _entry(document)
    count = len(meshed[0].triangles)
    if check_applies(document):
        refined = int(math.ceil(RESOLUTION_TRIANGLE_FACTOR * count))
        if refined > MAX_TRIANGLES:
            return {"detail": f"the resolution check's refined run would solve about {refined} triangles (4.1 times "
                              f"this mesh's {count}); Studio's 2D page solves at most {MAX_TRIANGLES} (a coarser "
                              f"mesh, or the check off){REFUSED_ELSEWHERE}",
                    "code": "E-MESH-COUNT", "path": f"physics.{name}.resolution_check"}
    instants = 1 if _steady(document) else len(document.si["study"]["time"])
    per, fixed = record_layout(len(meshed[0].nodes), count, instants, len(_names(document)))
    if fixed + per <= RECORD_BYTES:
        return None
    return {"detail": f"the record of this mesh ({count} triangles, {instants} instants) would hold about "
                      f"{(fixed + per) / 1e6:.3g} MB with the fields of one instant; Studio keeps at most "
                      f"{RECORD_BYTES / 1e6:.3g} MB (a coarser mesh or fewer study times){REFUSED_ELSEWHERE}",
            "code": "E-MESH-COUNT", "path": "mesh"}


def digests(result) -> dict:
    """{name: SHA-256} of every array of ``result.arrays()`` (C order, native dtype)."""
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(result.arrays().items())}


#: the field export's table (``physics2d_export``), steady and in time: the pressure head, the water content and the
#: degree of saturation at the nodes, the Darcy velocity per triangle (P0, two components), the seepage face's active
#: nodes and, for an atmospheric boundary, each node's state, at every instant of the run; the arrays as
#: ``simcase.run`` gives them
_MESH = {"node_coordinates": ("points", None, None), "triangles": ("cells", None, None),
         "triangle_regions": ("region", None, None)}
_FIELDS = ("pressure_head", "water_content", "degree_of_saturation", "seepage_active", "atmospheric_state")


def _export_table(record) -> dict:
    axis = "time" if isinstance(record.get("time"), dict) else None
    return {**_MESH, **({"time": ("axis", None, None)} if axis else {}),
            **{name: ("point", axis, None) for name in _FIELDS}, "darcy_velocity": ("cell", axis, "vector")}


EXPORT = {TYPE: _export_table}


# ----------------------------------------------------------------------------- the record

def _warnings(s) -> list:
    out = []
    for d in s.get("diagnostics") or []:
        if d.get("severity") not in ("warning", "info"):
            continue
        message = d["message"] + (f" (acknowledged: {d['acknowledged']})" if d.get("acknowledged") else "")
        out.append({"code": d["code"], "path": d.get("path") or None, "message": message})
    said = " ".join(d["message"] for d in s.get("diagnostics") or [])
    for w in s.get("engine_warnings") or []:
        text = w.get("message") if isinstance(w, dict) else str(w)
        if text and text not in said:
            out.append({"code": "engine", "path": None, "message": text})
    return out


def _front_words(s):
    """The kind's I-RICHARDS-FRONT-NOT-JUDGED words when the run carries them, else None."""
    return next((d["message"] for d in s.get("diagnostics") or [] if d["code"] == "I-RICHARDS-FRONT-NOT-JUDGED"), None)


def _conditions(e) -> dict:
    out = {}
    for key in CONDITIONS:
        names = e.get(key) or ({} if key not in ("seepage_face", "free_drainage") else [])
        for t in names:
            out.setdefault(t, key)
    return out


def _series(v, k):
    return v["values"][k] if isinstance(v, dict) and "values" in v else (v["value"] if isinstance(v, dict) else v)


def balance_line(inflow, change, residual, step_residual) -> str:
    """The balance line's words: the summary's ``fluid_balance_residual`` (over the run's largest step scale) and
    ``fluid_balance_step_residual`` (over the step's own), to six significant digits."""
    return (f"inflow {_six(inflow)} m², stored-water change {_six(change)} m², residual {_six(residual)} of the "
            f"step scale ({_six(step_residual)} of this step's own)")


def _six(v) -> str:
    """A number as the page shows it (6 significant digits, as the shell's sig): JavaScript's String(Number(...))."""
    x = float(f"{float(v):.6g}")
    if x == int(x) and abs(x) < 1e21:
        return str(int(x))
    text = repr(x)
    if "e" in text:
        mantissa, exponent = text.split("e")
        exponent = int(exponent)
        if -7 < exponent < 21:
            from decimal import Decimal
            return format(Decimal(text), "f")
        return f"{mantissa.removesuffix('.0')}e{'+' if exponent > 0 else '-'}{abs(exponent)}"
    return text


def _resolution_rows(s) -> list:
    rc = s.get("resolution_check")
    if rc is None:
        return []
    if not rc.get("applicable"):
        return [["Resolution check", f"not applicable: {rc.get('reason', '')}", None]]
    unit = "m²" if s.get("study_type") != "single" else "m²/s"
    change = rc["relative_change"]
    return [["Resolution check: coarse", rc["coarse"]["value"], unit],
            ["Resolution check: refined", rc["refined"]["value"], unit],
            ["Resolution check: relative change", f"{_six(change)} ({_six(100 * change)} %): {rc['meaning']}", None],
            ["Resolution check: refined mesh", f"{rc['refined_nodes']} nodes, {rc['refined_steps']} steps", None],
            ["Resolution check: verdict", s.get("front_resolution_note", ""), None]]


def _values(s, k, steady, flow_in, change, residual, step_residual, front, entering) -> list:
    rows = [["Engine", f"galerkin.richards, {s['study_type']}", None],
            ["Mesh", f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles", None]]
    if steady:
        rows.append(["Stored water per depth", s["fluid_volume_per_depth"]["value"], "m²"])
        rows.append(["Balance residual (engine)", s["balance_residual"]["value"], None])
        rows.append(["Newton iterations", s["iteration_count"], None])
    else:
        rows.append(["Time stepping", f"backward Euler, {s['steps']} steps, {s['substep_count'][k]} substep(s) in "
                                      "this step", None])
        rows.append(["Stored water per depth", s["fluid_volume_per_depth"]["values"][k], "m²"])
        stored = f"{_six(change)} m²" + (f" · {front}" if front and entering else "")
        rows.append(["Stored-water change since t₀", stored, None])
        rows.append(["Water balance", balance_line(flow_in, change, residual, step_residual), None])
        rows.append(["Fluid balance residual (engine, run scale)", residual, None])
        rows.append(["Fluid balance step residual (engine, step scale)", step_residual, None])
        rows.append(["Iterations in this step", s["iteration_count"][k], None])
    for t, sp in (s.get("seepage") or {}).items():
        if steady:
            rows.append([f"Seepage on {t}", f"{sp['active_nodes']} of {sp['nodes']} nodes active", None])
        else:
            first = sp.get("first_active_time")
            rows.append([f"Seepage on {t}", f"{sp['active_nodes'][k]} of {sp['nodes']} nodes active; first active "
                                            f"at {'never' if first is None else _six(first['value']) + ' s'}", None])
    if s.get("front_resolution_note") and s.get("resolution_check") is None:
        rows.append(["Front resolution", s["front_resolution_note"], None])
    rows += _resolution_rows(s)
    rows.append(["Other boundaries", s.get("other_boundaries", "no flow"), None])
    return rows


def _rows(s, e, k, steady, front) -> list:
    cond = _conditions(e)
    rates = s["outward_volumetric_flow_rate_per_depth"]
    inflow = s.get("cumulative_inflow_per_depth") or {}
    seepage = s.get("seepage") or {}
    out = []
    for t, key in cond.items():
        row = {"name": t, "condition": CONDITION_WORDS[key],
               "flow_rate": _series(rates[t], k) if t in rates else None,
               "inflow": None if steady or t not in inflow else inflow[t]["values"][k],
               "seepage": None}
        if t in seepage:
            sp = seepage[t]
            row["seepage"] = f"{sp['active_nodes'] if steady else sp['active_nodes'][k]} of {sp['nodes']}"
        takes = (steady and t in rates and float(_series(rates[t], 0)) < 0) or (
            not steady and t in inflow and max(inflow[t]["values"]) > 0)
        if front and takes:
            row["warnings"] = [{"code": "I-RICHARDS-FRONT-NOT-JUDGED", "message": front}]
        out.append(row)
    return out


COLUMNS = ({"key": "condition", "title": "condition", "unit": ""},
           {"key": "inflow", "title": "cumulative inflow (+ entering)", "unit": "m^2"},
           {"key": "flow_rate", "title": "outward flow rate in the step", "unit": "m^2/s"},
           {"key": "seepage", "title": "active seepage nodes", "unit": ""})
NOTE = ("Per metre of depth: the cumulative inflow is positive entering, the step's flow rate positive leaving (a "
        "flux or rain name gives its step mean); every boundary without a condition carries no flow.")


def record(result) -> dict:
    a = result.arrays()
    s = result.summary()
    name = s["physics_name"]
    e = next(iter(result.doc.si["physics"].values()))
    steady = s["study_type"] == "single"
    x = np.asarray(a["node_coordinates"], dtype=np.float64)
    tris = np.asarray(a["triangles"], dtype=np.int64)
    n, m = len(x), len(tris)
    h = np.asarray(a["pressure_head"], dtype=np.float64)
    theta = np.asarray(a["water_content"], dtype=np.float64)
    sat = np.asarray(a["degree_of_saturation"], dtype=np.float64)
    q = np.asarray(a["darcy_velocity"], dtype=np.float64)
    if steady:
        h, theta, sat, q = h[None], theta[None], sat[None], q[None]
    count = len(h)
    last = count - 1
    size = np.hypot(q[..., 0], q[..., 1])
    front = _front_words(s)
    from .physics2d_runs import RECORD_BYTES
    per, fixed = record_layout(n, m, count, len(_conditions(e)))
    kept = kept_instants(count, per, fixed, RECORD_BYTES)
    if not kept:                 # bound() refuses this before the solve; a record that cannot hold one instant
        kept = [last]
    scale = lambda v: float(np.abs(v).max()) if v.size else 0.0         # noqa: E731
    q_scale = scale(size)
    fields = [{"name": "pressure_head", "title": "h", "unit": "m", "where": "nodes", "values": b64(h[last], "f4"),
               "scale": scale(h)},
              {"name": "water_content", "title": "θ", "unit": "", "where": "nodes", "values": b64(theta[last], "f4"),
               "scale": scale(theta)},
              {"name": "degree_of_saturation", "title": "θ/θs", "unit": "", "where": "nodes",
               "values": b64(sat[last], "f4"), "scale": scale(sat)},
              {"name": "darcy_speed", "title": "|q|", "unit": "m/s", "where": "triangles", "of_vector": "magnitude",
               "values": b64(size[last], "f4"), "scale": q_scale},
              {"name": "darcy_velocity_x", "title": "q_x", "unit": "m/s", "where": "triangles", "of_vector": "x",
               "values": b64(q[last, :, 0], "f4"), "scale": q_scale},
              {"name": "darcy_velocity_y", "title": "q_y", "unit": "m/s", "where": "triangles", "of_vector": "y",
               "values": b64(q[last, :, 1], "f4"), "scale": q_scale}]
    if steady:
        fields = [{k: v for k, v in f.items() if k != "of_vector"} for f in fields]
    mesh = {"nodes": b64(x, "f8"), "node_count": int(n), "triangles": b64(tris, "u4"), "triangle_count": int(m),
            "boundary": {t: b64(np.asarray(v, dtype=int).reshape(-1, 2), "u4")
                         for t, v in sorted(result.mesh.boundary_edges.items())},
            "coordinates": ["x", "y"], "axisymmetric": False}
    seepage_nodes = {t: [int(i) for i in np.asarray(nodes, dtype=int)]
                     for t, nodes in result.solved.seepage_nodes.items()}
    extra = {"seepage": {t: {"nodes": seepage_nodes[t], "nodes_count": sp["nodes"],
                             "active_nodes": sp["active_nodes"] if not steady else [sp["active_nodes"]],
                             "first_active_time": None if steady or sp.get("first_active_time") is None
                             else sp["first_active_time"]["value"]}
                         for t, sp in (s.get("seepage") or {}).items()},
             "resolution_check": s.get("resolution_check"), "front_resolution_note": s.get("front_resolution_note"),
             "physics_name": name}
    out = {"mesh": mesh, "fields": fields, "default_field": "pressure_head",
           "vector": {"name": "darcy_velocity", "title": "q", "unit": "m/s", "interpolation": "p0",
                      "components": ["x", "y"], "values": b64(q[last], "f4")},
           "boundary": {"columns": list(COLUMNS), "rows": None, "depth": None, "note": NOTE},
           "balance": None, "warnings": _warnings(s), "richards": extra}
    if steady:
        out["values"] = _values(s, 0, True, None, None, None, None, front, False)
        out["boundary"]["rows"] = _rows(s, e, 0, True, front)
        out["history"] = None
        return out
    inflow = s["cumulative_inflow_per_depth"]
    stored = s["fluid_volume_per_depth"]["values"]
    entering = any(max(v["values"]) > 0 for v in inflow.values())
    values, rows = [], []
    for k in range(count):
        total_in = float(sum(v["values"][k] for v in inflow.values()))
        change = float(stored[k] - stored[0])
        values.append(_values(s, k, False, total_in, change, s["fluid_balance_residual"]["values"][k],
                              s["fluid_balance_step_residual"]["values"][k], front, entering))
        rows.append(_rows(s, e, k, False, front))
    times = [float(t) for t in s["time"]["values"]]
    out["values"], out["boundary"]["rows"] = values[-1], rows[-1]
    out["time"] = {"values": times, "unit": "s"}
    out["steps"] = {"fields": {f: [b64(arr[k], "f4") for k in kept]
                               for f, arr in (("pressure_head", h), ("water_content", theta),
                                              ("degree_of_saturation", sat))},
                    "vector": [b64(q[k], "f4") for k in kept], "boundary_rows": rows, "values": values,
                    **({"fields_at": kept} if len(kept) < count else {})}
    out["history"] = {"title": "Cumulative inflow per boundary name (+ entering) and the stored water, per metre of "
                               "depth", "unit": "m²", "x": {"values": times, "unit": "s"},
                      "series": [*({"name": f"inflow {t}", "values": list(v["values"])} for t, v in inflow.items()),
                                 {"name": "stored water", "values": list(stored)}]}
    return out
