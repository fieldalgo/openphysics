# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D run of a spinning component: what ``heat3d_runs`` adds for a ``mechanics.rotating_modes3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``). It has no temperature (``HEAT = False``) and a menu of the
modes at the document's ``mode_shape_speed`` (``MODES = True``); without that key a run has numbers and no shapes, and
every field answer is refused in ``NO_SHAPES``.

- Reading and the check on a kept mesh: the engine's reader and ``simcase.check_rotating_modes3d``, in its words.
- ``mesh_refusal``: Studio's own bound (``solve_limits``), below the engine's: a run estimated above 5 minutes or 4 GB is refused before the
  solve. The command line keeps the engine's bound alone, and the refusal says so.
- Solving: ``simcase.solve_rotating_modes3d`` in the transient heat run's child (``heat3d_transient.child``), which
  Cancel ends; ``write`` and ``held_from`` are this kind's files. At element order 2 the corner nodes come first, and
  the shapes keep those; a probe also uses the values at the middles of the edges (``quadratic_probe``).
- Values: the summary's numbers, one row per speed with one list per quantity (``speed_rows``), the critical speeds,
  and what the summary says about frames, stability and the static state.
- Fields: ``mode_shape_magnitude`` |phi| (relative: a mass-normalised shape has no length) of a mode, and
  ``static_displacement_magnitude`` (m).
- The record (``mechanics-rotating-modes3d-run-v1``) keeps at the surface nodes every mode's complex shape
  (``rotating_mode_shapes``: modes x nodes x 3 x (re, im), float32, factor exp(-i omega t)) and the static displacement
  (``static_displacement``: nodes x 3, m, float32), so an opened file draws every mode at every phase.
"""

from __future__ import annotations

import copy
import csv
import io
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

import simcase
from simcase import Document, mesh3d_from_arrays, reader

from . import heat3d_transient, quadratic_probe, run_warnings, solve_limits, wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "mechanics.rotating_modes3d"
RECORD = "mechanics-rotating-modes3d-run-v1"
HEAT = False
MODES = True
ERROR_PATH = True
UNIT = "relative"
FIELDS = {"mode_shape_magnitude": ("nodes", UNIT, "mode_shape_magnitude"),
          "static_displacement_magnitude": ("nodes", "m", "static_displacement_magnitude_m")}
DEFAULT_FIELD = "mode_shape_magnitude"
RECORD_FIELDS = ()
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: mode_shape_magnitude or static_displacement_magnitude"
NO_TEMPERATURE = "a run of a spinning component has no temperature"
MODE_WORDS = "mode: 1 to {count}"
NO_SHAPES = "this run saved no mode shapes: the document gives no mode_shape_speed"
EXPORTS = ("campbell.csv", "critical_speeds.csv")
NO_SUCH_EXPORT = "no such export: campbell.csv, critical_speeds.csv, cut.csv, surface.csv or run.json"
#: the engine's arrays the solve child writes when the result has them
SHAPES = ("mass_normalized_displacement", "displacement")
#: peak bytes an entry of the factor's profile (``solve_limits``) of this kind's solves, and without any
BYTES_PER_ENTRY, BASE_MEMORY = 161.0, 0.2e9
#: and a node and mode: twelve complex vectors of three components
BYTES_PER_NODE_MODE = 576.0
ADVICE = ", fewer speeds or fewer modes"

read = w.read
studio_words = w.studio_words


def _entry(doc: dict) -> dict:
    return next(iter(Document.from_dict(copy.deepcopy(doc)).si["physics"].values()))


def seconds(entry: dict, rows) -> float:
    """What the solves of the document's ``entry`` (SI) are estimated to take on a mesh of these profile rows
    (``solve_limits.rows_of``). The constants are from runs of 1,305 to 24,505 ten-node nodes on one thread (2026-12-23),
    slender and compact, chosen so that the measured time was at most 1.1 times the estimate; the memory's likewise.
    docs/packages/simcase/studio_3d.md has numbers."""
    speeds = entry["angular_velocity"]
    solves = (len(speeds) if isinstance(speeds, (list, tuple)) else 1) + (entry.get("mode_shape_speed") is not None)
    large = entry.get("static_deformation") == "large"
    each = 0.65 * (1 + int(entry["mode_count"]) / 12) + 0.35 * large + 0.35 * ("prestress_supports" in entry)
    critical = int(entry.get("critical_speed_count") or 0)
    return (4.5e-8 * float(np.sum(rows ** 2)) * (solves * each + (1 + critical / 15 if critical else 0))
            + solves * len(rows) * (8e-4 if large else 3e-4))


def mesh_refusal(doc: dict, mesh) -> dict | None:
    """Studio's bounds of the time and the memory on the run's mesh, before the solve child starts."""
    entry = _entry(doc)
    over = solve_limits.refusal(getattr(mesh, "mesh", mesh), int(entry["element_order"]), BYTES_PER_ENTRY,
                                base_memory=lambda rows: BASE_MEMORY + BYTES_PER_NODE_MODE * len(rows) * int(entry["mode_count"]),
                                seconds=lambda rows: seconds(entry, rows), advice=ADVICE)
    return {"message": over, "code": "E-MESH-COUNT", "path": "mesh.element_size"} if over else None


def check_on_mesh(doc: dict, mesh, refused) -> None:
    w.check_with(simcase.check_rotating_modes3d, doc, mesh, refused)
    over = mesh_refusal(doc, mesh)
    if over:
        raise refused(400, over.pop("message"), **over)


# ----------------------------------------------------------------------------- the child's files

@dataclass
class Held:
    """A finished run on the server: the mesh (metres), the shapes at its corner nodes (or an empty dict) and the
    engine summary."""
    mesh: object = field(repr=False)
    arrays: dict = field(repr=False)
    summary: dict = field(repr=False)
    edges: dict = field(repr=False, default_factory=dict)      # ``quadratic_probe``: of ten-node elements

    #: the study times of a dropped run (``Heat3DRuns._hold``): none
    time = np.zeros(0)

    @property
    def nbytes(self) -> int:
        return int(sum(a.nbytes for a in (*self.arrays.values(), *self.edges.values())) + np.asarray(self.mesh.nodes).nbytes
                   + np.asarray(self.mesh.tets).nbytes)


def write(out: Path, result) -> None:
    count = int(result.mesh.num_nodes)
    if result.shapes is not None:
        for name in SHAPES:
            np.save(out / f"{name}.npy", np.asarray(getattr(result, name))[..., :count, :], allow_pickle=False)
        quadratic_probe.save(out, result, SHAPES)
    (out / heat3d_transient.SUMMARY).write_text(reader.dumps(result.summary(), ensure_ascii=True, allow_nan=False),
                                                encoding="utf-8")


def held_from(workdir: str, mesh_arrays: dict, doc: dict, component: str) -> Held:
    out = Path(workdir)
    arrays = {name: np.load(out / f"{name}.npy", allow_pickle=False) for name in SHAPES if (out / f"{name}.npy").exists()}
    summary = json.loads((out / heat3d_transient.SUMMARY).read_text(encoding="utf-8"))
    mesh = mesh3d_from_arrays(mesh_arrays, doc, component)
    return Held(getattr(mesh, "mesh", mesh), arrays, summary, quadratic_probe.load(out, SHAPES))


# ----------------------------------------------------------------------------- answers of a mode

class ModeView:
    """One mode of a held run at ``mode_shape_speed``: its number (1-based), frequency (Hz, rotating frame), complex
    shape and the static displacement (m) at the corner nodes."""

    def __init__(self, held: Held, mode: int):
        self.mesh = held.mesh
        self.mode = mode
        self.shape = held.arrays["mass_normalized_displacement"][mode - 1]
        self.static = held.arrays["displacement"]
        self.edges = held.edges
        s = held.summary
        self.summary = s
        self.speed = s["mode_shape_speed"]["value"]
        row = next(r for r in s["speeds"] if r["angular_velocity"]["value"] == self.speed)
        self.frequency = row["modes"][mode - 1]["frequency"]["value"]


def at_mode(result: Held, value) -> ModeView:
    if not result.arrays:
        raise ValueError(NO_SHAPES)
    return ModeView(result, w.entry_of(len(result.arrays["mass_normalized_displacement"]), value, MODE_WORDS))


def node_values(view: ModeView, name: str) -> np.ndarray:
    if name == "mode_shape_magnitude":
        return w.modulus(view.shape)
    if name == "static_displacement_magnitude":
        return w.modulus(view.static)
    raise KeyError(name)


def tet_values(view, name: str):               # every field of this kind lives on the nodes
    raise KeyError(name)


def probe_values(view: ModeView, mesh, found) -> dict:
    corners = np.asarray(mesh.tets)[found.tetrahedron]
    shape = quadratic_probe.value(found, view.shape[corners], view.edges, "mass_normalized_displacement", view.mode - 1)
    static = quadratic_probe.value(found, view.static[corners], view.edges, "displacement")
    return {"mode": view.mode, "frequency": w.quantity(view.frequency, "Hz"),
            "angular_velocity": w.quantity(view.speed, "rad/s"),
            "mode_shape_magnitude": w.quantity(w.modulus(shape), UNIT),
            "static_displacement": {"value": [float(v) for v in static], "unit": "m"}}


# ----------------------------------------------------------------------------- values, record, exports

def speed_rows(summary: dict) -> tuple[list, list]:
    """``(rows, reasons)``: one row per speed of the summary with one list per quantity over the modes (100 speeds of 100
    modes stay small); ``stationary_absent`` indexes ``reasons``, the summary's words where a mode has no value in the
    stationary frame."""
    reasons, rows = [], []
    for row in summary["speeds"]:
        modes = row["modes"]
        absent = []
        for mode in modes:
            why = mode.get("stationary_frame_absent")
            if why is not None and why not in reasons:
                reasons.append(why)
            absent.append(None if why is None else reasons.index(why))
        seen = [mode["stationary_frame"] for mode in modes]
        rows.append({"angular_velocity": row["angular_velocity"]["value"], "stable": row["stable"],
                     "static_deformation_in_range": row["static_deformation_in_range"],
                     "unstable_static_modes": row["unstable_static_modes"],
                     "frequency": [m["frequency"]["value"] for m in modes],
                     "growth_rate": [m["growth_rate"]["value"] for m in modes],
                     "mode_stable": [m["stable"] for m in modes],
                     "whirl": [m["whirl_in_rotating_frame"]["value"] for m in modes],
                     "stationary_frequency": [None if v is None else v["frequency"]["value"] for v in seen],
                     "stationary_direction": [None if v is None else v["direction"] for v in seen],
                     "stationary_absent": absent})
    return rows, reasons


def values(result: Held, run, base: dict, mesh: dict) -> dict:
    s = result.summary
    rows, reasons = speed_rows(s)
    return {**base, "frame": s["frame"], "axisymmetric_rotor": s["axisymmetric_rotor"], "mode_count": s["mode_count"],
            "units": {"angular_velocity": "rad/s", "frequency": "Hz", "growth_rate": "1/s"},
            "speeds": rows, "stationary_absent_reasons": reasons,
            "unstable_speeds": s["unstable_speeds"]["angular_velocity"]["values"],
            "critical_speed_count": s["critical_speed_count"],
            "critical_speeds": [{"angular_velocity": c["critical_angular_velocity"]["value"],
                                 "relative_residual": c["relative_residual"]} for c in s.get("critical_speeds", [])],
            "static_deformation": s["static_deformation"], "mode_shape_speed": s["mode_shape_speed"],
            "element_order": s["element_order"], "mesh": mesh}


def record_menu(result: Held, kept, tri_tets) -> tuple[dict, dict]:
    if not result.arrays:
        return {}, {}
    used = np.asarray(kept.surface["surface_nodes"], dtype=np.int64)
    shapes = result.arrays["mass_normalized_displacement"][:, used]
    static = result.arrays["displacement"][used]
    packed = np.stack([shapes.real, shapes.imag], axis=-1).astype(np.float32)
    return ({"rotating_mode_shapes": packed, "static_displacement": static.astype(np.float32)},
            {"rotating_mode_shape_max": {"values": [float(v) for v in w.modulus(shapes).max(axis=1)], "unit": UNIT},
             "static_displacement_max": w.quantity(w.modulus(static).max(), "m")})


def warning_lines(summary: dict) -> list[str]:
    """The run's warnings as lines of a CSV's head: beside a frequency, wherever one is written."""
    return [f"# WARNING {d['code']} at {d['path']}: {' '.join(d['message'].split())}"
            for d in run_warnings.of_diagnostics(summary["diagnostics"])]


def header_lines(view: ModeView) -> list[str]:
    return [f"# mode: {view.mode} ({view.frequency!r} Hz in the frame that turns with the body) at {view.speed!r} rad/s",
            *warning_lines(view.summary)]


def _number(value):
    return "" if value is None else repr(float(value))


def export(run, name: str, header) -> tuple[bytes, str, str]:
    """``campbell.csv``: one row per speed and mode; ``critical_speeds.csv``: one row per critical speed."""
    v, out = run.values, io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    if name == "campbell.csv":
        lines = header("Campbell diagram") + [
            "# frequency_Hz, growth_rate and whirl are measured in the frame that turns with the body",
            "# stationary_*: the frame at rest, for a declared axisymmetric rotor; empty where a mode has no single value",
            "# each speed is sorted on its own: the same mode number at two speeds need not be the same mode",
            *warning_lines(run.result.summary)]
        out.write("".join(line + "\n" for line in lines))
        writer.writerow(["angular_velocity_rad_s", "angular_velocity_rpm", "mode", "frequency_Hz", "growth_rate_1_s",
                         "stable", "whirl", "stationary_frequency_Hz", "stationary_direction"])
        for row in v["speeds"]:
            speed = float(row["angular_velocity"])
            for k in range(len(row["frequency"])):
                writer.writerow([repr(speed), repr(speed * 30 / np.pi), k + 1, _number(row["frequency"][k]),
                                 _number(row["growth_rate"][k]), str(row["mode_stable"][k]).lower(), _number(row["whirl"][k]),
                                 _number(row["stationary_frequency"][k]), row["stationary_direction"][k] or ""])
    else:
        what = "critical speeds" if v["critical_speed_count"] else "critical speeds: none were asked for (critical_speed_count)"
        out.write("".join(line + "\n" for line in header(what) + [
            "# a frequency in the frame that turns with the body is zero", *warning_lines(run.result.summary)]))
        writer.writerow(["index", "angular_velocity_rad_s", "angular_velocity_rpm", "relative_residual"])
        for k, c in enumerate(v["critical_speeds"]):
            writer.writerow([k + 1, repr(float(c["angular_velocity"])), repr(float(c["angular_velocity"]) * 30 / np.pi),
                             repr(float(c["relative_residual"]))])
    return out.getvalue().encode("utf-8"), "text/csv", f"{run.id}-{name}"


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
