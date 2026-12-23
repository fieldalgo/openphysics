# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D run of natural frequencies under load: what ``heat3d_runs`` adds for a
``mechanics.prestressed_modes3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``). It has no temperature (``HEAT = False``) and a menu of modes
(``MODES = True``). Two sets of fields: the mode shapes, of one mode, relative; and the static solution that the
frequencies stand on, ``static_*``, in metres and pascals, the same whatever mode is asked for.

- Reading and the check on a kept mesh: the engine's reader and ``simcase.check_prestressed_modes3d``, in the engine's
  words, and Studio's memory bound (``solve_limits``), whose refusal says that the command line has no such bound.
- Solving: ``simcase.solve_prestressed_modes3d`` in the transient heat run's child (``heat3d_transient.child``), which
  Cancel ends.
- Fields per corner node (ten-node elements hold their corner nodes first); the static stress is per tetrahedron. A probe
  also uses the values at the middles of the edges (``quadratic_probe``).
- Values: per mode the frequency and the relative residual; the close pairs, the static state's largest
  values, ``unstable_static_modes`` and the engine's note on the unloaded frequencies.
- ``W-PRESTRESS-UNSTABLE`` and ``W-PRESTRESS-SUPPORT-RELEASED`` say when the frequencies are not those of a real state.
  Every export that holds a frequency carries the run's warnings: the lines of a CSV's head, ``warnings`` in run.json
  and in the record.
- The record (``mechanics-prestressed-modes3d-run-v1``) keeps every mode's shape and the whole static state at the
  surface, so that a run opened from a file shows them all without a solve.
"""

from __future__ import annotations

import csv
import io
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

import simcase
from simcase import mesh3d_from_arrays

from . import heat3d_transient, modes3d_runs, quadratic_probe, run_warnings, solve_limits, wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "mechanics.prestressed_modes3d"
RECORD = "mechanics-prestressed-modes3d-run-v1"
HEAT = False
MODES = True
ERROR_PATH = True
UNIT = modes3d_runs.UNIT
_AXES = {"x": 0, "y": 1, "z": 2}
_PAIRS = {"xx": (0, 0), "yy": (1, 1), "zz": (2, 2), "xy": (0, 1), "yz": (1, 2), "xz": (0, 2)}
#: field -> (where it lives, unit, CSV column)
STATIC_FIELDS = {"static_displacement": ("nodes", "m", None),
                 "static_displacement_magnitude": ("nodes", "m", "static_displacement_magnitude_m"),
                 **{f"static_displacement_{a}": ("nodes", "m", f"static_displacement_{a}_m") for a in _AXES},
                 "static_von_mises_stress": ("triangles", "Pa", "static_von_mises_stress_Pa"),
                 **{f"static_stress_{c}": ("triangles", "Pa", f"static_stress_{c}_Pa") for c in _PAIRS}}
FIELDS = {**modes3d_runs.FIELDS, **STATIC_FIELDS}
DEFAULT_FIELD = modes3d_runs.DEFAULT_FIELD
RECORD_FIELDS = ("static_displacement", "static_von_mises_stress", *(f"static_stress_{c}" for c in _PAIRS))
NO_CSV = "field: {field} is a vector; export its x, y and z components"
UNKNOWN_FIELD = f"field: one of {', '.join(FIELDS)}"
NO_TEMPERATURE = "a run of natural frequencies under load has no temperature field"
EXPORTS = ("frequencies.csv",)
NO_SUCH_EXPORT = modes3d_runs.NO_SUCH_EXPORT
#: the result arrays the solve child writes, by the result's attribute names
ARRAYS = ("frequency", "relative_residual", "mass_normalized_displacement", "static_displacement", "static_stress",
          "static_von_mises_stress")
NODAL = ("mass_normalized_displacement", "static_displacement")

read = w.read
studio_words = w.studio_words
record_surface = modes3d_runs.record_surface


def _order(doc: dict) -> int:
    (p,) = [p for p in doc["physics"].values() if isinstance(p, dict)]
    return 2 if p.get("element_order") == 2 else 1


def check_on_mesh(doc: dict, mesh, refused) -> None:
    w.check_with(simcase.check_prestressed_modes3d, doc, mesh, refused)
    over = solve_limits.refusal(getattr(mesh, "mesh", mesh), _order(doc))
    if over:
        raise refused(400, over, code="E-MESH-COUNT", path="mesh.element_size")


def mesh_refusal(doc: dict, mesh) -> dict | None:
    """Studio's memory bound on the run's mesh, before the solve child starts."""
    over = solve_limits.refusal(getattr(mesh, "mesh", mesh), _order(doc))
    return {"message": over, "code": "E-MESH-COUNT", "path": "mesh.element_size"} if over else None


# ----------------------------------------------------------------------------- the child's files

@dataclass
class Held:
    """A finished run on the server: the mesh (metres), the arrays of ``ARRAYS`` and the engine summary."""
    mesh: object = field(repr=False)
    arrays: dict = field(repr=False)
    summary: dict = field(repr=False)
    edges: dict = field(repr=False, default_factory=dict)      # ``quadratic_probe``: of ten-node elements

    #: the study times of a dropped run (``Heat3DRuns._hold``): none
    time = np.zeros(0)

    def __getattr__(self, name):
        arrays = self.__dict__.get("arrays") or {}
        if name in arrays:
            return arrays[name]
        raise AttributeError(name)

    @property
    def nbytes(self) -> int:
        return int(sum(a.nbytes for a in (*self.arrays.values(), *self.edges.values())) + np.asarray(self.mesh.nodes).nbytes
                   + np.asarray(self.mesh.tets).nbytes)


def write(out: Path, result) -> None:
    corners = len(np.asarray(result.mesh.nodes))
    arrays = {name: np.asarray(getattr(result, name)) for name in ARRAYS}
    arrays["mass_normalized_displacement"] = arrays["mass_normalized_displacement"][:, :corners]
    arrays["static_displacement"] = arrays["static_displacement"][:corners]
    quadratic_probe.save(out, result, NODAL)
    heat3d_transient.write_arrays(out, arrays, result.summary())


def held_from(workdir: str, mesh_arrays: dict, doc: dict, component: str) -> Held:
    out = Path(workdir)
    arrays = {name: np.load(out / f"{name}.npy", allow_pickle=False) for name in ARRAYS}
    summary = json.loads((out / heat3d_transient.SUMMARY).read_text(encoding="utf-8"))
    mesh = mesh3d_from_arrays(mesh_arrays, doc, component)
    return Held(getattr(mesh, "mesh", mesh), arrays, summary, quadratic_probe.load(out, NODAL))


# ----------------------------------------------------------------------------- answers

class ModeView(modes3d_runs.ModeView):
    """One mode of a run, with the static state beside it."""

    def __init__(self, held: Held, mode: int):
        super().__init__(held, mode)
        self.held = held
        self.arrays = held.arrays


def at_mode(result: Held, value) -> ModeView:
    return ModeView(result, modes3d_runs.mode_of(result, value))


def values(result: Held, run, base: dict, mesh: dict) -> dict:
    s = result.summary
    more = {"quadratic_nodes": s["mesh"]["quadratic_nodes"]} if "quadratic_nodes" in s["mesh"] else {}
    return {**base,
            "frequencies": [{"mode": m["index"], "frequency": m["frequency"], "relative_residual": m["relative_residual"]}
                            for m in s["modes"]],
            "close_pairs": s["close_pairs"], "element_order": s["element_order"],
            "static_state": s["static_state"], "unstable_static_modes": s["unstable_static_modes"],
            "unloaded_frequencies": s["unloaded_frequencies"], "mesh": {**mesh, **more}}


def node_values(view, name: str) -> np.ndarray:
    """A nodal field of a mode's view; the static ones of a held run too."""
    if name not in STATIC_FIELDS:
        return modes3d_runs.node_values(view, name)
    u = view.arrays["static_displacement"]
    if name == "static_displacement":
        return u
    if name == "static_displacement_magnitude":
        return np.linalg.norm(u, axis=1)
    return np.ascontiguousarray(u[:, _AXES[name.rsplit("_", 1)[1]]])


def tet_values(view, name: str) -> np.ndarray:
    if name == "static_von_mises_stress":
        return view.arrays["static_von_mises_stress"]
    a, b = _PAIRS[name.removeprefix("static_stress_")]
    return np.ascontiguousarray(view.arrays["static_stress"][:, a, b])


def probe_values(view: ModeView, mesh, found) -> dict:
    """The mode's values at the point, then the static state there, under names of its own."""
    corners, edges = np.asarray(mesh.tets)[found.tetrahedron], view.held.edges
    shape = quadratic_probe.value(found, view.shape[corners], edges, "mass_normalized_displacement", view.mode - 1)
    u = quadratic_probe.value(found, view.arrays["static_displacement"][corners], edges, "static_displacement")
    s = view.arrays["static_stress"][found.tetrahedron]
    return {**modes3d_runs.probe_values(view, mesh, found, shape),
            "static_displacement": {"value": [float(v) for v in u], "unit": "m"},
            "static_displacement_magnitude": w.quantity(np.linalg.norm(u), "m"),
            "static_stress": {"value": {c: float(s[a, b]) for c, (a, b) in _PAIRS.items()}, "unit": "Pa"},
            "static_von_mises_stress": w.quantity(view.arrays["static_von_mises_stress"][found.tetrahedron], "Pa")}


def record_ranges(surface: dict) -> dict:
    size = np.linalg.norm(np.asarray(surface["static_displacement"], dtype=np.float64).reshape(-1, 3), axis=1)
    out = w.ranges("static_displacement_magnitude", size, "m")
    for name in RECORD_FIELDS[1:]:
        out.update(w.ranges(name, surface[name], "Pa"))
    return out


def warning_lines(summary: dict) -> list[str]:
    """The run's warnings as lines of a CSV's head: beside a frequency, wherever one is written."""
    return [f"# WARNING {d['code']} at {d['path']}: {' '.join(d['message'].split())}"
            for d in run_warnings.of_diagnostics(summary["diagnostics"])]


def field_header_lines(view: ModeView, name: str) -> list[str]:
    """What a field export is of: a mode, or the static state, which belongs to no mode."""
    lines = warning_lines(view.held.summary)
    if name in STATIC_FIELDS:
        return ["# static state under the loads on the static supports (no mode)"] + lines
    return modes3d_runs.header_lines(view) + ["# relative values, without a unit"] + lines


def export(run, name: str, header) -> tuple[bytes, str, str]:
    """``frequencies.csv``: one row per mode."""
    out = io.StringIO()
    for line in header("natural frequencies under load") + [
            "# frequency in Hz; relative_residual: the eigen solve's relative residual"] + warning_lines(run.result.summary):
        out.write(line + "\n")
    rows = csv.writer(out, lineterminator="\n")
    rows.writerow(["mode", "frequency_Hz", "relative_residual"])
    for i, (f, r) in enumerate(zip(run.result.frequency.tolist(), run.result.relative_residual.tolist())):
        rows.writerow([i + 1, repr(f), repr(r)])
    return out.getvalue().encode("utf-8"), "text/csv", f"{run.id}-frequencies.csv"


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
