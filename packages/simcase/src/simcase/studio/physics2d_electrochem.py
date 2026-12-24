# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's electrochemistry adapter (``physics2d_runs.ADAPTERS['electrochem2d']``):
``electrochemistry.secondary2d`` and ``electrochemistry.tertiary2d`` through the public simcase API (``Document``,
``electrochemistry2d_mesh``, ``solve_electrochemistry2d``), the same mesh and solve as ``simcase.run``.

- Fields at the nodes (P1): the electrolyte potential φ (V); with porous electrodes the electrode potential φ₁ (V),
  which the engine gives as NaN outside the porous regions: those nodes are masked (``masks.no_solid``); for a
  tertiary run each species' concentration (mol/m³), in the summary's ``species`` order.
- No vector: the engine gives no current density.
- Rows, from the summary only, one per boundary name that a key names: the condition, the inward current per depth
  (positive entering the electrolyte, said in the column's title), its total over the depth when the summary gives
  it, the largest overpotential of a kinetic electrode and, tertiary, each species' inward rate per depth.
- The balance: the summary's relative charge balance, with the sum of the rows' currents.
- A transient run's record keeps every solved time on the shell's time axis (state 0 the initial state, which has no
  rows: the summary's ``steps`` start at the first solved time): the rows, values and balance at every time, the fields
  at the kept instants only. When fewer instants hold fields than the run has, ``steps.fields_at`` lists them (at most
  ``MAX_FIELD_INSTANTS``, and as many as fit the record's size with the rows at every time; the initial state, the
  first solved time and the last included, the rest evenly spaced: ``kept_of``). The history draws each boundary's
  current against time.
- The first solved state's values add the engine's first-step reports when the summary has them: the restart and why
  its first attempt stopped (``first_step_restarted``, ``first_attempt``), whether the step was checked against two
  half steps (``first_step_halved``), the steps that were (``halved_steps``) and the engine's rule of which are.
  Each state's values add its rounding floor rows (``rounding_floor_excess``), per row and per porous electrode. A
  diagnostic about the first step (``I-FIRST-STEP-RESTARTED``, ``W-STEP-HALVES-DISAGREE``) names that state
  (``instant``), so the page lists it there as well.

``bound`` refuses, after meshing and before the solve, a record that would exceed the shell's size. ``check_extra``
estimates the triangles (4 A / h²) and the time (a fit of runs on one machine), and the page asks before a run
estimated over 30 s (the page module's ``confirmAboveSeconds``).
"""
from __future__ import annotations

import hashlib

import numpy as np

import simcase
from simcase import Document

from .physics2d_porous import MAX_FIELD_INSTANTS
from .physics2d_runs import b64

ID = "electrochem2d"
TITLE = "Electrochemistry (current distributions)"
SECONDARY, TERTIARY = "electrochemistry.secondary2d", "electrochemistry.tertiary2d"
TYPES = (SECONDARY, TERTIARY)
#: Studio's bound: the secondary cell at 0.00625 mm (176,048 triangles) solves in 11.8 s with one thread; the record's
#: size binds before the time does
MAX_TRIANGLES = 100_000
#: seconds per triangle (steady) and per triangle and time step (transient), one thread, fitted on the shipped
#: examples refined to 0.00625 mm (secondary 176,048 triangles 11.8 s; binary layer 32,768 triangles 2.9 s; the
#: porous transient 20,104 triangles and 4 steps 7.7 s); estimates only
SECONDS_PER_TRIANGLE = {SECONDARY: 7e-5, TERTIARY: 9e-5}
SECONDS_PER_TRIANGLE_STEP = 1e-4
NO_SOLID_NOTE = "outside the porous electrodes: no solid phase"
#: a transient run's first state holds the engine's start for the potentials, not a solution (they have no equation
#: in time): the page shows no value there and leaves it out of the colour range
START_NOTE = "at t = 0 the potential is the solver's start, not a solution"
#: the engine's current rows by the field they balance (its rounding_floor_excess keys)
EXCESS_ROWS = {"electric_potential": "electrolyte current rows", "electrode_potential": "solid (electrode) current rows"}
RESTARTED_NOTE = ("stopped from the initial state and solved from the steady start (the potentials are algebraic: the "
                  "start does not choose the answer)")
#: the first attempt's reason, after RESTARTED_NOTE, in the engine's words
FIRST_ATTEMPT = "; the first attempt: {words}"
HALVED_ROW = "First step checked against two half steps"
#: which steps the engine checks against two half steps (galerkin.electrochemistry, HALVING_FALL = 0.5 and
#: HALVING_GROWTH = 2), beside the first step's rows
JUDGED_ROW = "Steps checked against two half steps"
JUDGING_RULE = ("the first step, when it was restarted or when a species fell at a free node by more than half of its "
                "largest initial value; a later step, when it is longer than twice the reference step (the first "
                "step, then the last later step checked; exactly twice is not checked), or when a species fell by the "
                "same rule measured from the step's start. Other steps are not checked, so a step with more than one "
                "solution among them is not detected")
RULE_ROW = "Which steps are checked against two half steps"
#: the diagnostics about the first step, which the page also lists at the first solved state
FIRST_STEP_CODES = ("I-FIRST-STEP-RESTARTED", "W-STEP-HALVES-DISAGREE")
INITIAL_NOTE = "initial state: nothing solved yet"
#: the keys that name a boundary, in the order the rows read them
CONDITIONS = ("electrodes", "prescribed_electric_potential", "inward_current_density", "prescribed_electrode_potential",
              "bulk", "prescribed_concentration", "inward_species_flux")
#: bytes of a record before base64: per node and kept state one float32 per field; the mesh once; the rows per state
MESH_BYTES_PER_NODE, MESH_BYTES_PER_TRIANGLE, BYTES_PER_FIELD_NODE = 17, 12, 4
JSON_BYTES_PER_STATE, JSON_BYTES_PER_ROW = 1500, 600
RECORD_MARGIN = 1.05


def read(doc: dict) -> Document:
    d = Document.from_dict(doc)
    d.validate()
    return d


def mesh(document):
    return simcase.electrochemistry2d_mesh(document)


def triangles(meshed) -> int:
    return int(len(meshed[0].triangles))


def solve(document, meshed):
    return simcase.solve_electrochemistry2d(document, meshed)


def _entry(document):
    (name, entry), = document.si["physics"].items()
    return name, entry


def _times(document):
    study = document.si["study"]
    t = study.get("time") if isinstance(study, dict) else None
    if t is None:
        return None
    return list(t["values"] if isinstance(t, dict) else t)


def _species(entry) -> list:
    return list((entry.get("species") or {}).keys())


def field_count(entry) -> int:
    return 1 + (1 if entry.get("porous_electrodes") else 0) + len(_species(entry))


def tagged(entry) -> list:
    """The boundary names a key names, in the order of CONDITIONS and then of each key."""
    out = []
    for key in CONDITIONS:
        for tag in (entry.get(key) or {}):
            if tag not in out:
                out.append(tag)
    return out


def condition_of(entry, tag) -> str:
    return ", ".join(key.replace("_", " ") for key in CONDITIONS if tag in (entry.get(key) or {}))


def record_bytes(nodes, triangles_, fields, states, rows, kept=None) -> int:
    """The estimated size of a record: the fields at ``kept`` instants (all ``states`` when not given) and once more at
    the top level, the rows at every state."""
    kept = states if kept is None else kept
    raw = (MESH_BYTES_PER_NODE * nodes + MESH_BYTES_PER_TRIANGLE * triangles_
           + BYTES_PER_FIELD_NODE * fields * nodes * (kept + 1))
    return int((raw * 4 / 3 + (JSON_BYTES_PER_STATE + JSON_BYTES_PER_ROW * rows) * states) * RECORD_MARGIN)


def keep_count(nodes, triangles_, fields, states, rows) -> int:
    """How many instants' fields the record keeps: at most MAX_FIELD_INSTANTS, and as many as fit RECORD_BYTES with the
    rows at every state (0: not even one)."""
    from .physics2d_runs import RECORD_BYTES
    keep = min(states, MAX_FIELD_INSTANTS)
    while keep and record_bytes(nodes, triangles_, fields, states, rows, keep) > RECORD_BYTES:
        keep -= 1
    return keep


def kept_of(count, keep) -> list:
    """The instants whose fields the record keeps, ``keep`` of them: all when ``keep`` reaches ``count``. Else the last
    (alone when ``keep`` is 1), the first solved instant (1; the first step is the one the engine restarts and judges,
    and a first step much longer than the next can hold a species' extreme there), and from 3 on the initial state (0:
    a species that only falls or only rises has its extreme there); the rest evenly spaced between 1 and the last."""
    if keep >= count:
        return list(range(count))
    if keep == 1:
        return [count - 1]
    if keep == 2:
        return [1, count - 1]
    # keep - 1 points from 1 to count - 1, at a spacing of (count - 2) / (keep - 2) > 1, so distinct after rounding
    return [0] + [round(1 + i * (count - 2) / (keep - 2)) for i in range(keep - 1)]


def _kept(meshed, entry, states) -> list:
    m = meshed if not isinstance(meshed, tuple) else meshed[0]
    return kept_of(states, keep_count(len(m.nodes), len(m.triangles), field_count(entry), states, len(tagged(entry))))


def _ends(words) -> str:
    return f"{words}; the document still runs in full from Python and the command line"


def bound(document, meshed):
    """A record that would exceed the shell's size is refused before the solve."""
    from .physics2d_runs import RECORD_BYTES
    _name, e = _entry(document)
    times = _times(document)
    states = len(times) if times else 1
    m = meshed[0]
    rows = len(tagged(e))
    if times:
        if keep_count(len(m.nodes), len(m.triangles), field_count(e), states, rows) >= 1:
            return None
        size = record_bytes(len(m.nodes), len(m.triangles), field_count(e), states, rows, 1)
    else:
        size = record_bytes(len(m.nodes), len(m.triangles), field_count(e), states, rows)
        if size <= RECORD_BYTES:
            return None
    what = (f"the record of one instant's fields and the rows of {states} states on this mesh ({len(m.triangles)} "
            "triangles)" if times else f"the record on this mesh ({len(m.triangles)} triangles)")
    change = "fewer study times or a coarser mesh" if times else "a coarser mesh"
    return {"detail": _ends(f"{what} would hold about {size / 1e6:.3g} MB; Studio keeps at most "
                            f"{RECORD_BYTES / 1e6:.3g} MB ({change})"),
            "code": "E-MESH-COUNT", "path": "study.time" if times else "mesh.element_size"}


def estimated_triangles(document) -> int | None:
    size = (document.si.get("mesh") or {}).get("element_size")
    if not size:
        return None
    d = next(iter(document.si["geometry"]["components"].values()))["domain"]
    area = (float(d["xmax"]) - float(d["xmin"])) * (float(d["ymax"]) - float(d["ymin"]))     # SI: square metres
    return int(round(4 * area / float(size) ** 2))


def check_extra(document) -> dict:
    """The estimated triangle count and solve time (estimates, not refusals)."""
    estimated = estimated_triangles(document)
    if estimated is None:
        return {}
    _name, e = _entry(document)
    times = _times(document)
    seconds = (SECONDS_PER_TRIANGLE_STEP * estimated * max(len(times) - 1, 1) if times else
               SECONDS_PER_TRIANGLE[e["type"]] * estimated)
    return {"estimated_triangles": estimated, "estimated_seconds": seconds}


#: the field export's table (``physics2d_export``): the potentials and each species its own array (``rows``); in time
#: every instant, the initial state included
_MESH = {"node_coordinates": ("points", None, None), "triangles": ("cells", None, None),
         "triangle_regions": ("region", None, None)}


def _export_table(record) -> dict:
    axis = "time" if isinstance(record.get("time"), dict) else None
    return {**_MESH, **({"time": ("axis", None, None)} if axis else {}),
            "electric_potential": ("point", axis, None), "electrode_potential": ("point", axis, None),
            "concentration": ("point", axis, "rows")}


EXPORT = {t: _export_table for t in TYPES}


def digests(result) -> dict:
    """{name: SHA-256} of every array of ``result.arrays()`` (C order, native dtype)."""
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(result.arrays().items())}


def _value(entry, key):
    return None if entry is None else entry["value"]


def _rows(state, entry, species, total):
    """The rows of one solved state (a summary or one of its ``steps``)."""
    rows = []
    for tag in tagged(entry):
        cur = (state.get("inward_current_per_depth") or {}).get(tag)
        row = {"name": tag, "condition": condition_of(entry, tag), "current": _value(cur, None) if cur else None,
               "overpotential": _value((state.get("maximum_overpotential") or {}).get(tag), None)}
        if total:
            row["total"] = _value((state.get("inward_current") or {}).get(tag), None)
        rates = (state.get("inward_species_rate_per_depth") or {}).get(tag) or {}
        for sp in species:
            row[f"rate_{sp}"] = _value(rates.get(sp), None)
        rows.append(row)
    return rows


def _values(state, s, entry, species, mesh_text, first=False):
    rows = [["Distribution", s["distribution"], None], ["Mesh", mesh_text, None],
            ["Newton iterations", state["iteration_count"], None],
            ["Final relative residual", state["relative_residual"]["value"], None],
            ["Relative charge balance", state["relative_charge_balance"]["value"], None]]
    for sp in species:
        if "relative_species_balance" in state:
            rows.append([f"Relative balance of {sp}", state["relative_species_balance"][sp]["value"], None])
        for key, label in (("minimum_concentration", "Minimum"), ("maximum_concentration", "Maximum")):
            if key in state:
                rows.append([f"{label} concentration of {sp}", state[key][sp]["value"], "mol/m³"])
    for region, v in (state.get("faradaic_current_per_depth") or {}).items():
        rows.append([f"Faradaic current per depth of {region}", v["value"], "A/m"])
    for region in (entry.get("porous_electrodes") or {}):
        v = (state.get("maximum_overpotential") or {}).get(region)
        if v is not None:
            rows.append([f"Largest overpotential of {region}", v["value"], "V"])
    # the engine's reports, shown when the summary has them (an older engine gives neither): the rounding floor of
    # each current row over its scale (above 1 the floor binds), and a first time step solved again from the steady
    # start
    for row, v in (state.get("rounding_floor_excess") or {}).items():
        rows.append([f"Rounding floor over scale, {excess_label(row)}", v["value"], None])
    if first:
        rows += first_step_rows(s)
    return rows


def excess_label(row) -> str:
    """The words of a rounding_floor_excess key: a row ("electrode_potential"), or a row of one porous electrode
    ("electrode_potential:electrode")."""
    field, _, region = str(row).partition(":")
    words = EXCESS_ROWS.get(field, field.replace("_", " "))
    return f"{words} of {region}" if region else words


def first_step_rows(s) -> list:
    """The first step's reports, as the summary gives them (an older summary has none of these keys): the restart,
    with the first attempt's reason in the engine's words when there is one, whether the step was checked against
    two half steps, and beside it the steps that were (``halved_steps``, when the summary has it) and the engine's
    rule of which steps are."""
    rows = []
    if s.get("first_step_restarted") is True:
        words = str(s.get("first_attempt") or "")
        rows.append(["First time step", RESTARTED_NOTE + (FIRST_ATTEMPT.format(words=words) if words else ""), None])
    if isinstance(s.get("first_step_halved"), bool):
        rows.append([HALVED_ROW, "yes" if s["first_step_halved"] else "no", None])
        if isinstance(s.get("halved_steps"), list):
            rows.append([JUDGED_ROW, judged_text(s), None])
        rows.append([RULE_ROW, JUDGING_RULE, None])
    return rows


def judged_text(s) -> str:
    """The steps the engine checked against two half steps (the summary's ``halved_steps``, step k ends at the k-th
    solved time): "step 2 (to t = 0.001 s), …", or "none"."""
    steps = s.get("steps") or []
    out = []
    for k in s["halved_steps"]:
        t = steps[k - 1]["time"] if 0 < k <= len(steps) else None
        out.append(f"step {k} (to t = {float(t['value']):.6g} {t['unit']})" if t else f"step {k}")
    return ", ".join(out) or "none"


def _balance(state):
    currents = [v["value"] for v in (state.get("inward_current_per_depth") or {}).values()]
    return {"what": "charge", "sum": float(sum(currents)), "ratio": state["relative_charge_balance"]["value"],
            "unit": "A/m"}


def warning_path(d, entry):
    """A diagnostic's path, as the page marks it. W-ROUNDING-RESOLUTION names porous_electrodes and, in its words, the
    electrode ("in 'electrode'"): the path is made that electrode's, so the warning marks its row. Every other path is
    the kind's."""
    path = d.get("path") or None
    if d.get("code") == "W-ROUNDING-RESOLUTION" and path and path.endswith(".porous_electrodes"):
        named = [r for r in (entry.get("porous_electrodes") or {}) if f" in {r!r}" in str(d.get("message", ""))]
        if len(named) == 1:
            return f"{path}.{named[0]}"
    return path


def record(result) -> dict:
    a = result.arrays()
    s = result.summary()
    entry = next(iter(result.doc.si["physics"].values()))
    species = list(s.get("species") or [])
    x = np.asarray(a["node_coordinates"], dtype=np.float64)
    tris = np.asarray(a["triangles"], dtype=np.int64)
    n = len(x)
    transient = "time" in a
    states = len(a["time"]) if transient else 1
    kept = _kept(result.mesh, entry, states) if transient else [0]

    def per_state(key):
        v = np.asarray(a[key], dtype=np.float64)
        return v if transient else v[None, ...]

    fields, steps_fields, masks = [], {}, {}
    phi = per_state("electric_potential")
    specs = [("electric_potential", "φ", "V", phi, None)]
    if "electrode_potential" in a:
        phi1 = np.array(per_state("electrode_potential"))
        # by triangle: a triangle outside every porous electrode has no solid phase, even when all three of its
        # nodes lie on electrodes (a separator one element thick); a node has none when no solid triangle holds it
        names = list(result.mesh.region_names)
        solid_regions = [names.index(r) for r in (entry.get("porous_electrodes") or {})]
        no_solid_tri = ~np.isin(np.asarray(a["triangle_regions"], dtype=np.int64), solid_regions)
        no_solid = np.ones(n, dtype=bool)
        no_solid[np.unique(tris[~no_solid_tri].ravel())] = False
        if not np.isfinite(phi1[:, ~no_solid]).all():
            raise ValueError("the electrode potential is not finite inside a porous electrode")
        phi1[:, no_solid] = 0.0
        masks["no_solid"] = {"nodes": b64(no_solid.astype(np.uint8), "u1"),
                             "triangles": b64(no_solid_tri.astype(np.uint8), "u1"), "note": NO_SOLID_NOTE}
        specs.append(("electrode_potential", "φ₁", "V", phi1, "no_solid"))
    if "concentration" in a:
        c = np.asarray(a["concentration"], dtype=np.float64)
        c = c if transient else c[None, ...]
        for i, sp in enumerate(species):
            specs.append((f"concentration_{sp}", f"c({sp})", "mol/m³", c[:, i, :], None))
    for key, title, unit, data, mask in specs:
        if not np.isfinite(data).all():
            raise ValueError(f"{key} has a value that is not finite")
        spec = {"name": key, "title": title, "unit": unit, "where": "nodes", "values": b64(data[-1], "f4"),
                "scale": float(np.abs(data).max()) if data.size else 0.0}
        if mask:
            spec["mask"] = mask
        if transient and key in ("electric_potential", "electrode_potential") and kept and kept[0] == 0:
            spec["no_value_at"], spec["no_value_note"] = [0], START_NOTE
        fields.append(spec)
        if transient:
            steps_fields[key] = [b64(data[k], "f4") for k in kept]
    total = "inward_current" in s
    mesh_text = f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles"
    columns = [{"key": "condition", "title": "condition", "unit": ""},
               {"key": "current", "title": "inward current per depth (+ into the electrolyte)", "unit": "A/m"}]
    if total:
        columns.append({"key": "total", "title": "inward current (+ into the electrolyte)", "unit": "A"})
    columns.append({"key": "overpotential", "title": "largest overpotential |η|", "unit": "V"})
    columns += [{"key": f"rate_{sp}", "title": f"inward rate of {sp} per depth (+ inward)", "unit": "mol/(m s)"}
                for sp in species]
    note = ("Per metre of depth, from the run's summary; positive entering the electrolyte (an electrode's anodic "
            "current is positive). The boundaries no key names are insulated.")
    out = {"mesh": {"nodes": b64(x, "f8"), "node_count": int(n), "triangles": b64(tris, "u4"),
                    "triangle_count": int(len(tris)),
                    "boundary": {t: b64(np.asarray(e, dtype=int).reshape(-1, 2), "u4")
                                 for t, e in sorted(result.mesh.boundary_edges.items())},
                    "coordinates": ["x", "y"], "axisymmetric": False},
           **({"masks": masks} if masks else {}),
           "fields": fields, "default_field": "electric_potential", "vector": None,
           "warnings": [{"code": d["code"], "path": warning_path(d, entry), "message": d["message"],
                         **({"instant": 1} if transient and d["code"] in FIRST_STEP_CODES else {})}
                        for d in s.get("diagnostics") or [] if d.get("severity") in ("warning", "info")]}
    if not transient:
        out.update({"values": _values(s, s, entry, species, mesh_text),
                    "boundary": {"columns": columns, "rows": _rows(s, entry, species, total), "depth": None,
                                 "note": note},
                    "balance": _balance(s), "history": None})
        return out
    times = [float(t) for t in a["time"]]
    solved = s["steps"]                       # one per time after the first

    def state_at(k):
        return None if k == 0 else solved[k - 1]

    blank = [{"name": tag, "condition": condition_of(entry, tag)} for tag in tagged(entry)]
    # the rows are small: rows, values and balance at every state; the fields at the kept instants only
    every = range(states)
    rows = [blank if k == 0 else _rows(state_at(k), entry, species, total) for k in every]
    values = [[["State", INITIAL_NOTE, None], ["Mesh", mesh_text, None]] if k == 0 else
              _values(state_at(k), s, entry, species, mesh_text, first=k == 1) for k in every]
    balances = [None if k == 0 else _balance(state_at(k)) for k in every]
    series = [{"name": tag, "values": [(st.get("inward_current_per_depth") or {}).get(tag, {}).get("value") for st in solved]}
              for tag in tagged(entry) if any(tag in (st.get("inward_current_per_depth") or {}) for st in solved)]
    out.update({"values": values[-1],
                "boundary": {"columns": columns, "rows": rows[-1], "depth": None, "note": note},
                "balance": balances[-1],
                "time": {"values": times, "unit": "s", "of": states},
                "steps": {"fields": steps_fields, "boundary_rows": rows, "values": values, "balance": balances,
                          **({"fields_at": kept} if len(kept) < states else {})},
                "history": {"title": "Inward current per depth of each boundary (+ into the electrolyte)", "unit": "A/m",
                            "x": {"values": times[1:], "unit": "s"}, "series": series}})
    return out
