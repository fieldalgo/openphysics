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
- A transient run's record keeps its states on the shell's time axis (state 0 the initial state, which has no rows:
  the summary's ``steps`` start at the first solved time); the history draws each boundary's current against time.

``bound`` refuses, after meshing and before the solve, a record that would exceed the shell's size. ``check_extra``
estimates the triangles (4 A / h²) and the time (a fit of runs on one machine), and the page asks before a run
estimated over 30 s (the page module's ``confirmAboveSeconds``).
"""
from __future__ import annotations

import hashlib

import numpy as np

import simcase
from simcase import Document

from .physics2d_porous import kept_instants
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


def record_bytes(nodes, triangles_, fields, states, rows) -> int:
    raw = (MESH_BYTES_PER_NODE * nodes + MESH_BYTES_PER_TRIANGLE * triangles_
           + BYTES_PER_FIELD_NODE * fields * nodes * (states + 1))
    return int((raw * 4 / 3 + (JSON_BYTES_PER_STATE + JSON_BYTES_PER_ROW * rows) * states) * RECORD_MARGIN)


def _ends(words) -> str:
    return f"{words}; the document still runs in full from Python and the command line"


def bound(document, meshed):
    """A record that would exceed the shell's size is refused before the solve."""
    from .physics2d_runs import RECORD_BYTES
    _name, e = _entry(document)
    times = _times(document)
    states = len(kept_instants(len(times))) if times else 1
    m = meshed[0]
    size = record_bytes(len(m.nodes), len(m.triangles), field_count(e), states, len(tagged(e)))
    if size <= RECORD_BYTES:
        return None
    what = (f"the record of {states} states on this mesh ({len(m.triangles)} triangles)" if times else
            f"the record on this mesh ({len(m.triangles)} triangles)")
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


def _values(state, s, entry, species, mesh_text):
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
        rows.append([f"Rounding floor over scale, {EXCESS_ROWS.get(row, row.replace('_', ' '))}", v["value"], None])
    if s.get("first_step_restarted") is True:
        rows.append(["First time step", RESTARTED_NOTE, None])
    return rows


def _balance(state):
    currents = [v["value"] for v in (state.get("inward_current_per_depth") or {}).values()]
    return {"what": "charge", "sum": float(sum(currents)), "ratio": state["relative_charge_balance"]["value"],
            "unit": "A/m"}


def warning_path(d, entry):
    """A diagnostic's path, as the page marks it. W-ROUNDING-RESOLUTION names porous_electrodes and, in its words, the
    electrode ("in 'electrode'"): the path is made that electrode's, so the warning marks its row."""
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
    kept = kept_instants(states)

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
           "warnings": [{"code": d["code"], "path": warning_path(d, entry), "message": d["message"]}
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
    rows = [blank if k == 0 else _rows(state_at(k), entry, species, total) for k in kept]
    values = [[["State", INITIAL_NOTE, None], ["Mesh", mesh_text, None]] if k == 0 else
              _values(state_at(k), s, entry, species, mesh_text) for k in kept]
    balances = [None if k == 0 else _balance(state_at(k)) for k in kept]
    series = [{"name": tag, "values": [(st.get("inward_current_per_depth") or {}).get(tag, {}).get("value") for st in solved]}
              for tag in tagged(entry) if any(tag in (st.get("inward_current_per_depth") or {}) for st in solved)]
    out.update({"values": values[-1],
                "boundary": {"columns": columns, "rows": rows[-1], "depth": None, "note": note},
                "balance": balances[-1],
                "time": {"values": [times[k] for k in kept], "unit": "s", "of": states,
                         **({"note": f"fields kept at {len(kept)} of {states} instants (evenly spaced); the history and "
                                     "the values have every instant"} if len(kept) < states else {})},
                "steps": {"fields": steps_fields, "boundary_rows": rows, "values": values, "balance": balances},
                "history": {"title": "Inward current per depth of each boundary (+ into the electrolyte)", "unit": "A/m",
                            "x": {"values": times[1:], "unit": "s"}, "series": series}})
    return out
