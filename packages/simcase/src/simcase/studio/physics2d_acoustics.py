# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D physics page's acoustics adapter (``physics2d_runs.ADAPTERS['acoustics2d']``): ``acoustics.thermoviscous2d``
documents with ``wall_model: "boundary_layer"`` (the Helmholtz equation with the boundary layers as a wall condition),
with or without porous absorbers, through the public simcase API (``Document``, ``thermoviscous2d_mesh``,
``solve_thermoviscous2d``): the same mesh and solve as ``simcase.run``. The resolved wall model (the kind's default)
is refused at the type row in named words: it stays Python and the command line.

- The axis is the frequency (S15): one step per kept frequency.
- Fields, P2 at the vertices and the edge midpoints (S17): |p| (Pa), the phase (degrees; no value where |p| is below
  1e-6 of that frequency's largest, S16) and the sound pressure level (dB re 20 µPa rms, 20 log10(|p| / (√2 · 20 µPa))). With a
  moving frame also the size of its displacement, √(|u_x|² + |u_y|²) (m; no value outside the regions whose frame moves).
- Rows per boundary a condition names, from the summary only: the condition, the mean pressure, the mean outward
  velocity and the specific impedance (each re, im).
- Values per frequency: the dissipations and powers (W per metre of depth in 2d, W over the revolution in
  axisymmetric), both boundary-layer thicknesses, the transmission (with W-TRANSMISSION-END beside the loss), the
  absorption coefficient ("not defined here" where the kind gives null, with the cut-on frequency), each porous
  region's effective density and bulk modulus, each perforated plate's dissipation, transfer impedance and hole
  velocity with its linear-model limit and its share of it, each acoustic screen's dissipation and transfer impedance,
  and the part of the porous dissipation lost in a moving frame.
- The balance (S19): input = viscous + thermal + absorbed (+ porous) (+ perforated plates) (+ screens), its closure;
  above CLOSURE_BOUND a warning. The moving frame's loss is part of the porous term.
- The one-third octave band values of the transmission loss and the absorption, where the document asks for them: steps in
  their graph and a table, each with what ``simcase.band_average`` says of it.
- The history over frequency (S18): the transmission loss, the absorption coefficient, the porous dissipation, and the
  losses in the perforated plates, the screens and the moving frame where the document has them.

``bound`` refuses, after meshing and before the solve, unknowns × frequencies above MAX_UNKNOWN_FREQUENCIES, and a
record that does not fit even with one frequency's fields; with fewer frequencies kept than solved, the fields are
kept at evenly spaced frequencies (``steps.fields_at``) and the values, boundary rows and balance at every one. ``check_extra`` estimates the triangles (4 A / h²) and the time (a fit of runs on
one machine), and the page asks before a run estimated over 30 s.
"""
from __future__ import annotations

import hashlib
import math

import numpy as np

import simcase
from simcase import Document, DocumentError

from .physics2d_child import b64

ID = "acoustics2d"
TITLE = "Acoustics with boundary-layer losses"
TYPE = "acoustics.thermoviscous2d"
TYPES = (TYPE,)
#: the kind bounds the unknowns (300,000, about 150,000 triangles); this is the page's bound on the triangles
MAX_TRIANGLES = 150_000
#: unknowns × frequencies: the resonator at 0.1 mm (158,000 unknowns, 12 frequencies, 1.9e6) solved in 102 s
MAX_UNKNOWN_FREQUENCIES = 2_000_000
#: s per frequency = SECONDS_SCALE × unknowns ** SECONDS_POWER, fitted on the resonator at 0.1 mm (8.5 s at 158,000
#: unknowns, the slower of the two cases measured; the lined duct at 0.7 mm gave 6.7 s at 172,000), one thread
SECONDS_POWER = 1.2
SECONDS_SCALE = 8.5 / 158_000 ** SECONDS_POWER
#: a moving frame adds FRAME_SECONDS_SCALE × its own unknowns ** FRAME_SECONDS_POWER: the coupled matrix fills in more.
#: Fitted on the foam with a film at 0.4 to 1.6 mm and on one that fills the tube (0.42 to 39.7 s for 13,000 to 281,000
#: unknowns in all), within a factor of 1.3 of each
FRAME_SECONDS_POWER = 1.5
FRAME_SECONDS_SCALE = 13.4 / 95_000 ** FRAME_SECONDS_POWER
#: the phase has no value where |p| is below this share of that frequency's largest |p|
PHASE_FLOOR = 1e-6
REFERENCE_RMS = 20e-6                     # Pa, the reference of the sound pressure level
#: the power balance "balances" at or below this closure (30 times the worst measured on the cases of the table)
CLOSURE_BOUND = 1e-9
PHASE_NOTE = "|p| below 1e-6 of its largest at this frequency: no phase"
LEVEL_NOTE = "|p| = 0: no level"
FRAME_NOTE = "no moving frame here"
NO_ABSORPTION = "not defined here (see W-ABSORPTION-PLANE-WAVE)"
CONDITIONS = ("prescribed_acoustic_pressure", "outward_normal_velocity", "specific_acoustic_impedance")
#: bytes of a record before base64: the mesh once (coordinates float64, triangles and edges uint32), per kept frequency
#: three float32 fields at the P2 nodes, and those of the last kept frequency once more (the record's top-level fields);
#: JSON rows per frequency and per boundary. The resonator at 0.1 mm with one frequency kept measured 8.42 MB against
#: an estimate of 8.93 MB (before counting the top-level fields again, 6.29 MB: the first estimate missed them)
# a triangle in the record: its three node indices (uint32) and its region (uint32, physics2d_runs.regions_of)
MESH_BYTES_PER_NODE, MESH_BYTES_PER_TRIANGLE, MESH_BYTES_PER_EDGE = 17, 16, 8
FIELDS, BYTES_PER_VALUE = 3, 4               # one more field with a moving frame, and its mask: a byte per node and triangle
JSON_BYTES_PER_FREQUENCY, JSON_BYTES_PER_BOUNDARY = 3000, 900
RECORD_MARGIN = 1.05


def read(doc: dict) -> Document:
    d = Document.from_dict(doc)
    d.validate()
    name, entry = next(iter(d.si["physics"].items()))
    if entry.get("wall_model") != "boundary_layer":
        where = f"physics.{name}.wall_model"
        raise DocumentError(f"{where}: Studio's 2D page runs acoustics.thermoviscous2d with wall_model "
                            f"\"boundary_layer\" (the boundary layers as a wall condition); this document's model is "
                            f"\"{entry.get('wall_model')}\", which resolves the layers and stays Python and the command line",
                            path=where, code="E-CONTRACT")
    return d


def mesh(document):
    return simcase.thermoviscous2d_mesh(document)


def triangles(meshed) -> int:
    return int(len(meshed[0].triangles))


def solve(document, meshed):
    return simcase.solve_thermoviscous2d(document, meshed)


def _entry(document):
    (name, entry), = document.si["physics"].items()
    return name, entry


def frequencies(entry) -> list:
    f = entry["frequency"]
    if isinstance(f, dict) and "bands" in f:
        b = f["bands"]
        return simcase.band_frequencies(b["from"], b["to"], b["frequencies_per_band"])
    values = f["values"] if isinstance(f, dict) else f
    return [float(v) for v in (values if isinstance(values, (list, tuple)) else [values])]


def tagged(entry) -> list:
    out = []
    for key in CONDITIONS:
        for tag in (entry.get(key) or {}):
            if tag not in out:
                out.append(tag)
    return out


def moving_regions(entry) -> set:
    """The regions whose porous frame moves."""
    return {region for region, porous in (entry.get("porous_regions") or {}).items() if porous.get("frame") == "moving"}


def moving_triangles(mesh, entry):
    """Which triangles of ``mesh`` lie in a region whose frame moves (all False without one)."""
    wanted = moving_regions(entry)
    return np.isin(np.asarray(mesh.regions), [i for i, name in enumerate(mesh.region_names) if name in wanted])


def frame_unknowns(mesh, entry) -> int:
    """The two displacements of the moving frames at their P2 nodes."""
    held = np.asarray(mesh.triangles)[moving_triangles(mesh, entry)]
    return 2 * (len(np.unique(held)) + edge_count(held)) if len(held) else 0


def edge_count(triangles_) -> int:
    t = np.asarray(triangles_, dtype=np.int64)
    pairs = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    return int(len(np.unique(pairs, axis=0)))


def record_bytes(nodes, triangles_, edges, kept, frequencies_, boundaries, frame=False) -> int:
    raw = MESH_BYTES_PER_NODE * nodes + MESH_BYTES_PER_TRIANGLE * triangles_ + MESH_BYTES_PER_EDGE * edges
    raw += (FIELDS + frame) * BYTES_PER_VALUE * (nodes + edges) * (kept + 1) + frame * (nodes + triangles_)
    return int((raw * 4 / 3 + (JSON_BYTES_PER_FREQUENCY + JSON_BYTES_PER_BOUNDARY * boundaries) * frequencies_)
               * RECORD_MARGIN)


def kept_frequencies(count, keep) -> list:
    """The frequencies whose fields the record keeps: all when ``keep`` reaches ``count``, else ``keep`` evenly spaced
    indices, the first and the last included."""
    if keep >= count:
        return list(range(count))
    if keep == 1:
        return [count - 1]
    return sorted({int(round(i * (count - 1) / (keep - 1))) for i in range(keep)})


def keep_count(nodes, triangles_, edges, count, boundaries, frame=False) -> int:
    """How many frequencies' fields fit in the record (0: not even one)."""
    from .physics2d_child import RECORD_BYTES
    keep = count
    while keep and record_bytes(nodes, triangles_, edges, keep, count, boundaries, frame) > RECORD_BYTES:
        keep -= 1
    return keep


def _ends(words) -> str:
    return f"{words}; the document still runs in full from Python and the command line"


def bound(document, meshed):
    """unknowns × frequencies, then the record's size: refused before the solve, with the estimate."""
    from .physics2d_child import RECORD_BYTES
    name, e = _entry(document)
    m = meshed[0]
    n, t = len(m.nodes), len(m.triangles)
    edges = edge_count(m.triangles)
    more, count, frame = frame_unknowns(m, e), len(frequencies(e)), bool(moving_regions(e))
    unknowns = n + edges + more
    if unknowns * count > MAX_UNKNOWN_FREQUENCIES:
        return {"detail": _ends(f"the mesh gives {unknowns} unknowns at {count} frequencies, {unknowns * count} in all; "
                                f"Studio's 2D page solves at most {MAX_UNKNOWN_FREQUENCIES} (about "
                                f"{_seconds(n + edges, count, more):.3g} s here; fewer frequencies or a larger element_size)"),
                "code": "E-MESH-COUNT", "path": f"physics.{name}.frequency"}
    if keep_count(n, t, edges, count, len(tagged(e)), frame) < 1:
        size = record_bytes(n, t, edges, 1, count, len(tagged(e)), frame)
        return {"detail": _ends(f"the record of one frequency's fields on this mesh ({t} triangles) would hold about "
                                f"{size / 1e6:.3g} MB; Studio keeps at most {RECORD_BYTES / 1e6:.3g} MB (a larger "
                                "element_size)"), "code": "E-MESH-COUNT", "path": "mesh.element_size"}
    return None


def _seconds(pressures, count, displacements=0) -> float:
    return (SECONDS_SCALE * pressures ** SECONDS_POWER + FRAME_SECONDS_SCALE * displacements ** FRAME_SECONDS_POWER) * count


def estimated_triangles(document) -> int | None:
    size = (document.si.get("mesh") or {}).get("element_size")
    if not size:
        return None
    d = next(iter(document.si["geometry"]["components"].values()))["domain"]
    area = (float(d["xmax"]) - float(d["xmin"])) * (float(d["ymax"]) - float(d["ymin"]))     # SI: square metres
    return int(round(4 * area / float(size) ** 2))


def layout(doc) -> dict:
    """``{"layout": simcase.acoustic_places(doc)}``: where a plate, a screen or a film can lie and which walls a moving
    frame would touch; {} where the geometry itself is refused."""
    try:
        return {"layout": simcase.acoustic_places(doc)}
    except (DocumentError, KeyError, TypeError, AttributeError, ValueError):
        return {}


#: the check route adds it to a refusal, so that a form can still offer the places and the walls
refused_extra = layout


def check_extra(document) -> dict:
    """The estimated triangles and solve time (estimates, not refusals), about two P2 unknowns of the pressure per
    triangle and four of a moving frame; and the layout."""
    held, estimated = layout(document.data), estimated_triangles(document)
    if estimated is None:
        return held
    _name, e = _entry(document)
    moves = moving_regions(e)
    share = sum(held["layout"]["area_share"][region] for region in moves) if moves else 0.0
    return {**held, "estimated_triangles": estimated,
            "estimated_seconds": _seconds(2 * estimated, len(frequencies(e)), 4 * estimated * share)}


def digests(result) -> dict:
    """{name: SHA-256} of every array of ``result.arrays()`` (C order, native dtype)."""
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(result.arrays().items())}


def level(magnitude):
    """dB re 20 µPa rms of an amplitude |p| (NaN where |p| is 0)."""
    with np.errstate(divide="ignore"):
        out = 20 * np.log10(np.asarray(magnitude, dtype=np.float64) / (math.sqrt(2) * REFERENCE_RMS))
    out[~np.isfinite(out)] = np.nan
    return out


def phase(p):
    """degrees of a complex p; NaN where |p| is below PHASE_FLOOR of its largest."""
    out = np.degrees(np.angle(p))
    size = np.abs(p)
    out[size < PHASE_FLOOR * size.max()] = np.nan
    return out


def _v(entry):
    return None if entry is None else entry["value"]


def _complex(entry):
    return None if entry is None else f"{entry['re']:.6g} {'+' if entry['im'] >= 0 else '−'} {abs(entry['im']):.6g} i"


def _powers(row, axisymmetric):
    end = "" if axisymmetric else "_per_depth"
    get = lambda k: _v(row.get(k + end))
    # the interior impedances of a kind (plates, screens): their dissipation summed; None where the document has none
    lost = lambda key: (sum(_v(p["interior_impedance_dissipation" + end]) for p in row[key].values())
                        if row.get(key) else None)
    return {"input": get("acoustic_input_power"), "viscous": get("viscous_dissipation"),
            "thermal": get("thermal_dissipation"), "absorbed": get("impedance_absorbed_power"),
            "porous": get("porous_dissipation") if ("porous_dissipation" + end) in row else None,
            "frame": get("frame_dissipation") if ("frame_dissipation" + end) in row else None,      # a part of "porous"
            "plates": lost("perforated_plates"), "screens": lost("acoustic_screens")}


def _share(plate):
    """The hole velocity in percent of the limit of the linear model."""
    return 100 * _v(plate["hole_particle_velocity"]) / _v(plate["hole_particle_velocity_limit"])


def _balance(row, axisymmetric):
    w = _powers(row, axisymmetric)
    # a porous frame's dissipation (frame_dissipation) is part of the porous dissipation, not a term of its own
    spent = (w["viscous"] + w["thermal"] + w["absorbed"] + (w["porous"] or 0.0) + (w["plates"] or 0.0)
             + (w["screens"] or 0.0))
    terms = max(abs(w["input"]), abs(w["viscous"]), abs(w["thermal"]), abs(w["absorbed"]), abs(w["porous"] or 0.0),
                abs(w["plates"] or 0.0), abs(w["screens"] or 0.0))
    ratio = abs(w["input"] - spent) / terms if terms > 0 else 0.0
    del w["frame"]                   # counted in the porous dissipation already
    for key in ("plates", "screens"):
        if w[key] is None:
            del w[key]               # without perforated plates or screens the balance is the one registered
    return {"what": "power", "unit": "W" if axisymmetric else "W/m", **w, "ratio": ratio, "bound": CLOSURE_BOUND}


def _rows(row, entry):
    out = []
    for tag in tagged(entry):
        b = (row.get("boundaries") or {}).get(tag) or {}
        p, v, z = b.get("mean_acoustic_pressure"), b.get("mean_outward_normal_velocity"), b.get("specific_acoustic_impedance")
        out.append({"name": tag, "condition": ", ".join(k.replace("_", " ") for k in CONDITIONS if tag in (entry.get(k) or {})),
                    "p_re": p and p["re"], "p_im": p and p["im"], "v_re": v and v["re"], "v_im": v and v["im"],
                    "z_re": z and z["re"], "z_im": z and z["im"]})
    return out


def _values(row, s, entry, axisymmetric, mesh_text, transmission_warning):
    per = "W" if axisymmetric else "W/m"
    words = " over the revolution" if axisymmetric else " per metre of depth"
    w = _powers(row, axisymmetric)
    out = [["Frequency", row["frequency"]["value"], "Hz"],
           [f"Acoustic input power{words}", w["input"], per],
           [f"Viscous dissipation{words}", w["viscous"], per],
           [f"Thermal dissipation{words}", w["thermal"], per],
           [f"Absorbed at the impedances{words}", w["absorbed"], per]]
    if w["porous"] is not None:
        out.append([f"Porous dissipation{words}", w["porous"], per])
    if w["frame"] is not None:
        out.append([f"Of the porous dissipation, in the porous frame{words}", w["frame"], per])
    for plate, p in (row.get("perforated_plates") or {}).items():
        end = "" if axisymmetric else "_per_depth"
        out += [[f"Dissipation in the perforated plate {plate}{words}", _v(p["interior_impedance_dissipation" + end]), per],
                [f"Transfer impedance of {plate}", _complex(p["interior_transfer_impedance"]), "Pa s/m"],
                [f"Largest hole particle velocity in {plate}", _v(p["hole_particle_velocity"]), "m/s"],
                [f"Linear-model limit of that velocity in {plate}", _v(p["hole_particle_velocity_limit"]), "m/s"],
                [f"Share of that limit in {plate} (at the drive as given)", _share(p), "%"]]
    for screen, p in (row.get("acoustic_screens") or {}).items():
        end = "" if axisymmetric else "_per_depth"
        out += [[f"Dissipation in the screen {screen}{words}", _v(p["interior_impedance_dissipation" + end]), per],
                [f"Transfer impedance of {screen}", _complex(p["interior_transfer_impedance"]), "Pa s/m"]]
    out += [["Viscous boundary-layer thickness", row["viscous_boundary_layer_thickness"]["value"], "m"],
            ["Thermal boundary-layer thickness", row["thermal_boundary_layer_thickness"]["value"], "m"]]
    if "transmission_loss" in row:
        t = s["transmission"]
        out += [[f"Pressure transfer ratio ({t['to']} / {t['from']})", _complex(row["pressure_transfer_ratio"]), None],
                ["Power transmission coefficient", _v(row["power_transmission_coefficient"]), None],
                ["Transmission loss", _v(row["transmission_loss"]), "dB"]]
        if transmission_warning:
            out.append(["Transmission loss: W-TRANSMISSION-END", transmission_warning, None])
    if "sound_absorption_coefficient" in row:
        a = row["sound_absorption_coefficient"]
        out.append([f"Sound absorption coefficient at {s['absorption']['at']}", NO_ABSORPTION if a is None else a["value"], None])
        out.append(["First cut-on frequency there", s["absorption"]["cut_on_frequency"]["value"], "Hz"])
    for region, info in (s.get("porous_regions") or {}).items():
        fluid = next((x for x in info["effective_fluid"] if x["index"] == row["index"]), None)
        if fluid is not None:
            out.append([f"Effective density of {region} ({info['model']})", _complex(fluid["mass_density"]), "kg/m³"])
            out.append([f"Effective bulk modulus of {region}", _complex(fluid["bulk_modulus"]), "Pa"])
    out.append(["Mesh", mesh_text, None])
    return out


def _warnings(s, path, balances):
    out = []
    for d in s.get("diagnostics") or []:
        if d.get("severity") not in ("warning", "info"):
            continue
        message = d["message"] + (f" (acknowledged: {d['acknowledged']})" if d.get("acknowledged") else "")
        out.append({"code": d["code"], "path": d.get("path") or None, "message": message})
    said = " ".join(d["message"] for d in s.get("diagnostics") or [])
    for w in s.get("engine_warnings") or []:
        if w["message"] not in said:
            out.append({"code": "engine", "path": None, "message": f"at {w['frequency']} Hz: {w['message']}"})
    over = [(b["ratio"], f) for b, f in balances if b["ratio"] > CLOSURE_BOUND]
    if over:
        worst, f = max(over)
        out.append({"code": "W-POWER-BALANCE", "path": path,
                    "message": f"the power balance closes to {worst:.3g} at {f:.6g} Hz, above {CLOSURE_BOUND:g}"})
    return out


def _band(row, unit):
    """One band as the page shows it: its nominal frequency, edges, value and what is to be said about it."""
    note = row.get("reason") or {"unresolved": "unresolved", "not judged": "not judged"}.get(row["resolution"], "")
    if note == "unresolved":
        words, fitted = "" if unit in ("1", None) else f" {unit}", row.get("fitted_value")
        note += (f": about {_v(fitted):.4g}{words} with what lies between the frequencies" if fitted is not None else
                 ": what it would be with more frequencies is not known")
        if row.get("advised_frequencies_per_band"):
            note += f"; solve again with about {row['advised_frequencies_per_band']} frequencies per band and look again"
    return {"nominal": row["nominal_frequency"]["value"], "lower": row["lower_edge"]["value"], "upper": row["upper_edge"]["value"],
            "value": _v(row["value"]), "note": note}


def record(result) -> dict:
    a = result.arrays()
    s = result.summary()
    name = next(iter(result.doc.si["physics"]))
    entry = result.doc.si["physics"][name]
    axisymmetric = bool(result.axisymmetric)
    x = np.asarray(a["node_coordinates"], dtype=np.float64)
    tris = np.asarray(a["triangles"], dtype=np.int64)
    edges = np.asarray(a["edges"], dtype=np.int64)
    p = np.asarray(a["acoustic_pressure"])
    f = [float(v) for v in a["frequency"]]
    n, count = len(x), len(f)
    if p.shape != (count, n + len(edges)) or not np.isfinite(p).all():
        raise ValueError("the acoustic pressure is not finite at the P2 nodes")
    moves = "frame_displacement" in a
    keep = keep_count(n, len(tris), len(edges), count, len(tagged(entry)), moves)
    kept = kept_frequencies(count, keep)
    magnitude = np.abs(p)
    specs = [("acoustic_pressure_magnitude", "|p|", "Pa", magnitude, None),
             ("acoustic_pressure_phase", "phase of p", "deg", np.array([phase(q) for q in p]), PHASE_NOTE),
             ("sound_pressure_level", "SPL", "dB", np.array([level(m) for m in magnitude]), LEVEL_NOTE)]
    masks = {}
    if moves:                                # NaN off the frame; the mask marks the triangles, since a gas triangle in a
        size = np.sqrt((np.abs(a["frame_displacement"]) ** 2).sum(axis=2))      # corner can have all its nodes on the frame
        off = ~moving_triangles(result.mesh, entry)
        specs.append(("frame_displacement_magnitude", "|u| of the moving frame", "m", size, FRAME_NOTE))
        masks["no_frame"] = {"nodes": b64(np.isnan(size[0, :n]).astype(np.uint8), "u1"),
                             "triangles": b64(off.astype(np.uint8), "u1"), "note": FRAME_NOTE}
    fields, steps_fields = [], {}
    for key, title, unit, data, note in specs:
        finite = data[np.isfinite(data)]
        spec = {"name": key, "title": title, "unit": unit, "where": "nodes", "interpolation": "p2",
                "values": b64(data[kept[-1]], "f4"), "scale": float(np.abs(finite).max()) if finite.size else 0.0}
        if note:
            spec["no_value_note"] = note
        if note is FRAME_NOTE:
            spec["mask"] = "no_frame"
        fields.append(spec)
        steps_fields[key] = [b64(data[k], "f4") for k in kept]
    rows_by_frequency = s["frequencies"]
    transmission_warning = "; ".join(d["message"] for d in s.get("diagnostics") or [] if d["code"] == "W-TRANSMISSION-END")
    mesh_text = (f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles, "
                 f"{n + len(edges) + frame_unknowns(result.mesh, entry)} P2 unknowns")
    # the rows are small: values, boundary rows and balance at every frequency; the fields at the kept ones only
    values = [_values(rows_by_frequency[k], s, entry, axisymmetric, mesh_text, transmission_warning) for k in range(count)]
    rows = [_rows(rows_by_frequency[k], entry) for k in range(count)]
    balances = [_balance(rows_by_frequency[k], axisymmetric) for k in range(count)]
    columns = [{"key": "condition", "title": "condition", "unit": ""},
               {"key": "p_re", "title": "mean p, re", "unit": "Pa"}, {"key": "p_im", "title": "mean p, im", "unit": "Pa"},
               {"key": "v_re", "title": "mean v_n, re (+ out of the gas)", "unit": "m/s"},
               {"key": "v_im", "title": "mean v_n, im", "unit": "m/s"},
               {"key": "z_re", "title": "specific impedance, re", "unit": "Pa s/m"},
               {"key": "z_im", "title": "specific impedance, im", "unit": "Pa s/m"}]
    note = ("Means over each boundary a condition names, from the run's summary, time dependence exp(-i omega t); "
            "the impedance is mean p over mean v_n with v_n out of the gas. Every other boundary is a wall.")
    series = []
    if s.get("transmission"):
        series.append({"name": "Transmission loss", "unit": "dB", "values": [_v(r.get("transmission_loss")) for r in rows_by_frequency]})
    if s.get("absorption"):
        series.append({"name": f"Sound absorption coefficient at {s['absorption']['at']}", "unit": "1",
                       "values": [_v(r.get("sound_absorption_coefficient")) for r in rows_by_frequency]})
    if any("porous_dissipation" + ("" if axisymmetric else "_per_depth") in r for r in rows_by_frequency):
        series.append({"name": "Porous dissipation", "unit": "W" if axisymmetric else "W/m",
                       "values": [_powers(r, axisymmetric)["porous"] for r in rows_by_frequency]})
    for key, title in (("plates", "Loss in the perforated plates"), ("screens", "Loss in the screens"),
                       ("frame", "Loss in the moving frame")):
        lost = [_powers(r, axisymmetric)[key] for r in rows_by_frequency]
        if lost[0] is not None:
            series.append({"name": title, "unit": "W" if axisymmetric else "W/m", "values": lost})
    held = s.get("bands") or {}
    for item in series:
        rows_of = held.get("transmission_loss" if item["name"] == "Transmission loss" else "sound_absorption_coefficient" if
                           item["name"].startswith("Sound absorption") else "")
        if rows_of:
            item["bands"] = [_band(r, item["unit"]) for r in rows_of]
    boundary = {t: b64(np.asarray(e, dtype=int).reshape(-1, 2), "u4") for t, e in sorted(result.mesh.boundary_edges.items())}
    return {"mesh": {"nodes": b64(x, "f8"), "node_count": int(n), "triangles": b64(tris, "u4"),
                     "triangle_count": int(len(tris)), "edges": b64(edges, "u4"), "edge_count": int(len(edges)),
                     "boundary": boundary, "coordinates": ["r", "z"] if axisymmetric else ["x", "y"],
                     "axisymmetric": axisymmetric},
            **({"masks": masks} if masks else {}),
            "fields": fields, "default_field": "acoustic_pressure_magnitude", "vector": None,
            # the three fields are of one complex pressure: a reader that interpolates (the cut line) rebuilds
            # p = |p| exp(i phase) at the P2 nodes, interpolates it and takes |p|, the phase and the SPL from it
            "complex": {"magnitude": "acoustic_pressure_magnitude", "phase": "acoustic_pressure_phase",
                        "phase_unit": "deg", "level": "sound_pressure_level", "reference_rms": REFERENCE_RMS,
                        "phase_floor": PHASE_FLOOR},
            "values": values[-1], "boundary": {"columns": columns, "rows": rows[-1], "depth": None, "note": note},
            "balance": balances[kept[-1]],
            "frequency": {"values": f, "unit": "Hz"},
            "steps": {"fields": steps_fields, "boundary_rows": rows, "values": values, "balance": balances,
                      **({"fields_at": kept} if len(kept) < count else {})},
            "history": {"form": "spectrum", "title": "Over frequency, at every solved frequency",
                        "x": {"values": f, "unit": "Hz"}, "series": series} if series else None,
            "warnings": _warnings(s, f"physics.{name}", list(zip(balances, f)))}
