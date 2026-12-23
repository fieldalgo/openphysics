# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D moisture run: what ``heat3d_runs`` adds for a ``moisture.transient3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``); ``hygrothermal3d_runs`` adds the stresses. It has no
temperature (``HEAT = False``) and a menu of stored times (``MODES = True``): all of them up to ``MAXIMUM_ENTRIES``,
otherwise that many spread evenly, the first and the last among them; the last when a request names none.

- Reading and the check on a kept mesh: the engine's reader and ``simcase.check_moisture3d``, in the engine's words.
- Solving: ``simcase.solve_moisture3d`` in the transient heat run's child (``heat3d_transient.child``), which Cancel
  ends; ``write`` and ``held_from`` are this kind's files.
- Fields at a stored time: ``relative_humidity`` per node (the default; no value at the nodes of impermeable
  regions alone) and ``moisture_concentration`` per tetrahedron (its mean; the concentration jumps between regions).
- Values: per menu entry the time, the absorbed mass and the range of the humidity; the exposure mass, the largest
  mass imbalance, the mean concentration per region at the last time, and the mesh.
- The record (``moisture-transient3d-run-v1``) keeps every entry's fields at the surface: ``time_node_fields``
  (entries x node fields x surface nodes) and ``time_triangle_fields`` (entries x triangle fields x triangles).
"""

from __future__ import annotations

import copy
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

import simcase
from simcase import Document, mesh3d_from_arrays

from . import heat3d_transient, run_warnings, wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "moisture.transient3d"
RECORD = "moisture-transient3d-run-v1"
HEAT = False
MODES = True
ERROR_PATH = True
FIELDS = {"relative_humidity": ("nodes", "1", "relative_humidity"),
          "moisture_concentration": ("triangles", "kg/m^3", "moisture_concentration_kg_m3")}
DEFAULT_FIELD = "relative_humidity"
RECORD_FIELDS = ()
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: relative_humidity or moisture_concentration"
NO_TEMPERATURE = "a moisture run has no temperature"
MODE_WORDS = "time: 1 to {count}"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"
#: the most stored times a run's menu offers and its record keeps
MAXIMUM_ENTRIES = 12
#: the result arrays the solve child writes, by the result's attribute names
ARRAYS = ("time", "relative_humidity")

read = w.read
studio_words = w.studio_words


def reading_warnings(doc: dict) -> list:
    """The reader's warnings of the document, shown beside its inputs: a study without a longest step, above all."""
    return run_warnings.of(None, Document.from_dict(copy.deepcopy(doc)))


def check_on_mesh(doc: dict, mesh, refused) -> None:
    w.check_with(simcase.check_moisture3d, doc, mesh, refused)


def size_refusal(doc: dict, nodes: int) -> str | None:
    """None: the engine refuses a run over its bounds in the child, before it solves."""
    return None


# ----------------------------------------------------------------------------- the child's files

@dataclass
class Held:
    """A finished run on the server: the mesh (metres), the arrays of ``ARRAYS`` over every stored time, the
    saturated concentration of each tetrahedron and the engine summary."""
    mesh: object = field(repr=False)
    arrays: dict = field(repr=False)
    summary: dict = field(repr=False)

    def __post_init__(self):
        materials = self.summary["materials"]
        sealed = set(self.summary["impermeable_regions"])
        table = [0.0 if r in sealed else
                 materials[self.summary["regions"][r]["material"]]["saturated_moisture_concentration"]["value"]
                 for r in self.mesh.region_names]
        self.saturated = np.array(table)[np.asarray(self.mesh.regions)]
        self.dry = np.ones(self.mesh.num_nodes, dtype=bool)          # the nodes of impermeable regions alone
        self.dry[np.asarray(self.mesh.tets)[self.saturated > 0]] = False
        count = len(self.time)
        self.entries = np.unique(np.linspace(0, count - 1, min(count, MAXIMUM_ENTRIES)).round().astype(int))

    @property
    def time(self) -> np.ndarray:
        return self.arrays["time"]

    @property
    def nbytes(self) -> int:
        return int(sum(a.nbytes for a in self.arrays.values()) + np.asarray(self.mesh.nodes).nbytes
                   + np.asarray(self.mesh.tets).nbytes)


def write(out: Path, result) -> None:
    heat3d_transient.write_arrays(out, {name: getattr(result, name) for name in ARRAYS}, result.summary())


def read_files(workdir: str, mesh_arrays: dict, doc: dict, component: str, names) -> Held:
    out = Path(workdir)
    arrays = {name: np.load(out / f"{name}.npy", allow_pickle=False) for name in names}
    summary = json.loads((out / heat3d_transient.SUMMARY).read_text(encoding="utf-8"))
    mesh = mesh3d_from_arrays(mesh_arrays, doc, component)
    return Held(getattr(mesh, "mesh", mesh), arrays, summary)


def held_from(workdir: str, mesh_arrays: dict, doc: dict, component: str) -> Held:
    return read_files(workdir, mesh_arrays, doc, component, ARRAYS)


# ----------------------------------------------------------------------------- answers at a stored time

class TimeView:
    """One menu entry of a held run: the mesh, the entry (``mode``, 1-based), its stored time (s) and index."""

    def __init__(self, held: Held, entry: int):
        self.held = held
        self.mesh = held.mesh
        self.mode = entry
        self.index = int(held.entries[entry - 1])
        self.time = float(held.time[self.index])

    def __getitem__(self, name) -> np.ndarray:
        return self.held.arrays[name][self.index]


def at_mode(result: Held, value) -> TimeView:
    count = len(result.entries)
    return TimeView(result, count if value is None else w.entry_of(count, value, MODE_WORDS))


def node_values(view: TimeView, name: str) -> np.ndarray:
    if name == "relative_humidity":
        return np.where(view.held.dry, np.nan, view["relative_humidity"])
    raise KeyError(name)


def tet_values(view: TimeView, name: str) -> np.ndarray:
    if name == "moisture_concentration":
        return view.held.saturated * view["relative_humidity"][np.asarray(view.mesh.tets)].mean(axis=1)
    raise KeyError(name)


def probe_values(view: TimeView, mesh, found) -> dict:
    """The time and, in a region that takes up moisture, the humidity and the concentration at the point."""
    corners = np.asarray(mesh.tets)[found.tetrahedron]
    saturated = float(view.held.saturated[found.tetrahedron])
    humidity = float(found.barycentric @ view["relative_humidity"][corners])
    return {"time_index": view.mode, "time": w.quantity(view.time, "s"), "impermeable": saturated == 0,
            "relative_humidity": None if saturated == 0 else w.quantity(humidity, "1"),
            "moisture_concentration": w.quantity(saturated * humidity, "kg/m^3")}


def values(result: Held, run, base: dict, mesh: dict) -> dict:
    s = result.summary
    rows = [{"index": k + 1, "stored_index": int(i), "time": w.quantity(result.time[i], "s"),
             **{name: w.quantity(s[key]["values"][i], s[key]["unit"]) for name, key in time_keys(s).items()}}
            for k, i in enumerate(result.entries)]
    return {**base, "times": rows, "stored_times": len(result.time), "time_steps": s["time_steps"],
            "maximum_step": s["maximum_step"], "impermeable_regions": s["impermeable_regions"],
            "exposure_mass": s["exposure_mass"],
            "largest_mass_imbalance": w.quantity(np.abs(s["moisture_mass_imbalance"]["values"]).max(), "kg"),
            "mean_moisture_concentration_by_region": {
                r: w.quantity(v["values"][-1], v["unit"]) for r, v in s["mean_moisture_concentration_by_region"].items()},
            "mesh": mesh}


def time_keys(summary: dict) -> dict:
    """Values row key -> summary key (one value per stored time)."""
    keys = {"moisture_mass": "moisture_mass", "minimum_relative_humidity": "minimum_relative_humidity",
            "maximum_relative_humidity": "maximum_relative_humidity"}
    return {**keys, **{k: k for k in ("maximum_displacement", "maximum_von_mises_stress") if k in summary}}


def record_fields(result: Held, kept, tri_tets, node_names, triangle_names, node_of, tet_of, units) -> tuple[dict, dict]:
    used = np.asarray(kept.surface["surface_nodes"], dtype=np.int64)
    views = [TimeView(result, k + 1) for k in range(len(result.entries))]
    arrays = {"time_node_fields": np.asarray([[node_of(v, n)[used] for n in node_names] for v in views]),
              "time_triangle_fields": np.asarray([[tet_of(v, n)[tri_tets] for n in triangle_names] for v in views])}
    extra = {"time_node_field_names": list(node_names), "time_triangle_field_names": list(triangle_names)}
    for packed, names in (("time_node_fields", node_names), ("time_triangle_fields", triangle_names)):
        for j, name in enumerate(names):
            per = [w.ranges(name, arrays[packed][k, j], units[name][1]) for k in range(len(views))]
            for end in ("min", "max"):
                extra[f"{name}_{end}"] = {"values": [None if r[f"{name}_{end}"] is None else r[f"{name}_{end}"]["value"]
                                                     for r in per], "unit": units[name][1]}
    return {k: v.astype(np.float32) for k, v in arrays.items()}, extra


def record_menu(result: Held, kept, tri_tets) -> tuple[dict, dict]:
    return record_fields(result, kept, tri_tets, ("relative_humidity",), ("moisture_concentration",), node_values,
                         tet_values, FIELDS)


def header_lines(view: TimeView) -> list[str]:
    return [f"# time: {view.time!r} s (stored time {view.index})"]


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
