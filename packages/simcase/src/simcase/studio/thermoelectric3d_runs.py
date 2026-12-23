# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D thermoelectric run: what ``heat3d_runs`` adds for ``thermoelectric.steady3d`` and
``thermoelectric.transient3d`` documents.

- Reading: the engine's reader, in its words, code and path (``wave3d_common.read``).
- Solving: ``simcase.solve_thermoelectric3d`` in the spawn child of ``heat3d_transient``, for both types, so Cancel
  ends it. The child writes the arrays and the engine's summary (``write``); the parent reads them (``held_from``).
- Values: the summary's keys unchanged without its wall-clock ``timing``, its ``diagnostics`` included, and for a
  steady run ``temperature_min`` and ``temperature_max`` with their places, as the 3D heat run gives them.
- Fields: ``temperature`` and ``electric_potential`` (per node); a steady run also has ``current_density_magnitude``
  and ``heat_flux_magnitude`` (per tetrahedron). A transient run's temperature is at the study times and its
  potential belongs to an interval: the one asked for with time index i ends at study time i, so index 0 has none.
- Contacts: the solved mesh has a node on each side of a contact, so the run gets a surface of its own
  (``kept_for``). Every surface triangle takes the values of its own region's side, and each contact face is held
  twice, once per side, under two face ids (``of``: the id of the model's face).
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

from simcase import mesh3d_from_arrays, reader

from . import wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

STEADY = "thermoelectric.steady3d"
TRANSIENT = "thermoelectric.transient3d"
RECORDS = {STEADY: "thermoelectric-steady3d-run-v1", TRANSIENT: "thermoelectric-transient3d-run-v1"}
ERROR_PATH = True
TABLES = True                       #: a temperature table of the thermal conductivity is taken
#: field -> (where it lives, unit, CSV column)
FIELDS = {"temperature": ("nodes", "K", "temperature_K"),
          "electric_potential": ("nodes", "V", "electric_potential_V"),
          "current_density_magnitude": ("triangles", "A/m^2", "current_density_magnitude_A_per_m2"),
          "heat_flux_magnitude": ("triangles", "W/m^2", "heat_flux_magnitude_W_per_m2")}
STEADY_ONLY = ("current_density_magnitude", "heat_flux_magnitude")
#: the surface fields a steady record keeps beside the temperature
RECORD_FIELDS = ("electric_potential", *STEADY_ONLY)
UNKNOWN_FIELD = "field: temperature, electric_potential, current_density_magnitude or heat_flux_magnitude"
STEADY_FIELD = "field: {field} is given by a steady run only"
NO_POTENTIAL = ("time: electric_potential belongs to an interval, named by the study time it ends at; index 0 ends no "
                "interval")
SUMMARY = "summary.json"
_STEADY_ARRAYS = ("temperature", "electric_potential", "current_density", "heat_flux")
_TRANSIENT_ARRAYS = ("time", "temperature", "electric_potential")

read = w.read
studio_words = w.studio_words


@dataclass
class Held:
    """A finished run on the server: the solved mesh, its arrays, the engine's summary and, with contacts,
    ``source``, the kept mesh's node of every node. ``HELD_TIMES``: whether it answers at study times."""
    mesh: object = field(repr=False)
    arrays: dict = field(repr=False)
    summary: dict = field(repr=False)
    source: np.ndarray | None = field(default=None, repr=False)
    interval: int | None = None                 #: the interval a view answers the potential of

    def __getattr__(self, name):
        try:
            return self.__dict__["arrays"][name]
        except KeyError:
            raise AttributeError(name) from None

    @property
    def HELD_TIMES(self) -> bool:
        return "time" in self.arrays

    @property
    def time(self) -> np.ndarray:                       # a steady run has none (``Heat3DRuns._hold``)
        return self.arrays.get("time", np.zeros(0))

    @property
    def nbytes(self) -> int:
        return int(sum(a.nbytes for a in self.arrays.values()) + np.asarray(self.mesh.nodes).nbytes
                   + np.asarray(self.mesh.tets).nbytes)


def size_refusal(doc: dict, nodes: int) -> str | None:
    """None: the engine refuses a document over its bounds, before it solves."""
    return None


# ----------------------------------------------------------------------------- the solve child

def child_refusal(doc: dict, exc) -> dict:
    """The engine's refusal of a solve: its words, code and path."""
    words, code, path = w.refusal(exc)
    return {"message": studio_words(doc, words), "code": code, "path": path}


def write(out: Path, result) -> None:
    """Write a result of ``simcase.solve_thermoelectric3d`` in the child's directory."""
    names = _TRANSIENT_ARRAYS if np.ndim(result.temperature) == 2 else _STEADY_ARRAYS
    arrays = {name: np.asarray(getattr(result.solution, name), dtype=np.float64) for name in names}
    if result.split is not None:
        arrays.update(split_nodes=np.asarray(result.mesh.nodes, dtype=np.float64),
                      split_tets=np.asarray(result.mesh.tets, dtype=np.int64), split_source=np.asarray(result.split.source))
    np.savez(out / "result.npz", **arrays)
    (out / SUMMARY).write_text(reader.dumps(result.summary(), ensure_ascii=True, allow_nan=False), encoding="utf-8")


def held_from(workdir: str, mesh_arrays: dict, doc: dict, component: str) -> Held:
    out = Path(workdir)
    with np.load(out / "result.npz", allow_pickle=False) as f:
        arrays = {k: f[k] for k in f.files}
    summary = json.loads((out / SUMMARY).read_text(encoding="utf-8"))
    mesh = mesh3d_from_arrays(mesh_arrays, doc, component)
    mesh = getattr(mesh, "mesh", mesh)
    source = arrays.pop("split_source", None)
    if source is not None:
        mesh = type(mesh)(arrays.pop("split_nodes"), arrays.pop("split_tets"), regions=mesh.regions,
                          region_names=mesh.region_names)
    return Held(mesh, arrays, summary, source)


# ----------------------------------------------------------------------------- the two sides of a contact

def kept_for(kept, held: Held):
    """The kept mesh as this run shows it: itself without a contact, else a copy whose surface is the solved mesh's."""
    if held.source is None:
        return kept
    from .mesh3d_jobs import pack_surface_view
    tets, source = np.asarray(held.mesh.tets, dtype=np.int64), np.asarray(held.source, dtype=np.int64)
    names, mesh_names = list(kept.answer["region_names"]), list(held.mesh.region_names)
    regions = np.asarray(held.mesh.regions, dtype=np.int64)
    s = {k: np.asarray(v, dtype=np.int64) for k, v in kept.surface.items()}
    triangles = s["surface_nodes"][s["surface_triangles"]]                         # in the kept mesh's numbers
    # the one or two tetrahedra of every surface triangle
    corners = source[tets]
    size = np.int64(source.max() + 1)

    def key(faces):
        f = np.sort(faces, axis=1)
        return (f[:, 0]*size + f[:, 1])*size + f[:, 2]
    slots = key(corners[:, [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]].reshape(-1, 3))
    order = np.argsort(slots, kind="stable")
    owner = np.repeat(np.arange(len(tets)), 4)[order]
    slots, want = slots[order], key(triangles)
    first, count = np.searchsorted(slots, want), np.searchsorted(slots, want, "right") - np.searchsorted(slots, want)
    one, two = owner[first], owner[first + count - 1]
    colour = np.array([mesh_names.index(names[c]) if c >= 0 else -1 for c in s["surface_regions"]], dtype=np.int64)
    swap = regions[two] == colour
    one, two = np.where(swap, two, one), np.where(swap, one, two)                   # one: the side of the colour

    def copies(t, nodes):
        at = (corners[t][:, None, :] == nodes[:, :, None]).argmax(axis=2)
        return np.take_along_axis(tets[t], at, axis=1)
    here, there = copies(one, triangles), copies(two, triangles)
    contact = np.flatnonzero((count == 2) & ~np.any(here == there, axis=1))
    # each contact face becomes two: the model's id keeps the coloured side, a new id shows the other
    view = json.loads(json.dumps({k: v for k, v in kept.answer.items() if k not in (
        "positions", "indices", "triangle_faces", "triangle_regions", "edge_indices", "edge_faces")}))
    faces, other = s["surface_faces"], []
    for face in np.unique(faces[contact]).tolist():
        rows = contact[faces[contact] == face]
        for side in np.unique(regions[two[rows]]).tolist():
            new, name = len(view["faces"]), mesh_names[side]
            view["faces"].append({**view["faces"][face], "id": new, "of": face, "minus": [name], "plus": []})
            mine = rows[regions[two[rows]] == side]
            other.append((mine, new, names.index(name)))
        view["faces"][face].update(minus=[], plus=sorted({mesh_names[r] for r in regions[one[rows]].tolist()}))
    parts = [here, *(there[mine] for mine, _f, _r in other)]
    face_of = np.concatenate([faces, *(np.full(len(mine), f) for mine, f, _r in other)])
    region_of = np.concatenate([s["surface_regions"], *(np.full(len(mine), r) for mine, _f, r in other)])
    used, local = np.unique(np.concatenate(parts), return_inverse=True)
    nodes = np.asarray(held.mesh.nodes, dtype=np.float64)
    arrays = {"nodes": nodes, "surface_nodes": used, "surface_triangles": local.reshape(-1, 3),
              "surface_faces": face_of, "surface_regions": region_of}
    answer = pack_surface_view(view, arrays, {k: kept.answer[k] for k in ("region_names", "stats", "estimate",
                                                                          "diagnostics")}, kept.key)
    return replace(kept, nodes=nodes, tetrahedra=tets, answer=answer,
                   surface={k: arrays[k] for k in ("surface_nodes", "surface_triangles", "surface_faces", "surface_regions")})


# ----------------------------------------------------------------------------- answers

def run_values(held: Held, studio: dict) -> dict:
    from . import heat3d_transient
    out = heat3d_transient.values(held.summary, studio)
    if not held.HELD_TIMES:
        t, mesh = held.temperature, held.mesh
        for name, node in (("temperature_min", int(np.argmin(t))), ("temperature_max", int(np.argmax(t)))):
            tet = int(np.flatnonzero(np.any(np.asarray(mesh.tets) == node, axis=1))[0])
            out[name] = {"value": float(t[node]), "unit": "K", "node": node, "position_m": mesh.nodes[node].tolist(),
                         "region": mesh.region_names[int(mesh.regions[tet])],
                         "quantity": name.replace("temperature_min", "minimum_temperature").replace(
                             "temperature_max", "maximum_temperature")}
    return out


def at_time(held: Held, i: int) -> Held:
    """The view of a transient run whose potential is the interval's that ends at study time ``i``."""
    if i == 0:
        raise ValueError(NO_POTENTIAL)
    return replace(held, interval=i - 1)


def check_field(held: Held, name: str) -> None:
    if held.HELD_TIMES and name in STEADY_ONLY:
        raise ValueError(STEADY_FIELD.format(field=name))


def node_values(held: Held, name: str) -> np.ndarray:
    values = held.arrays[name]
    return values if held.interval is None else values[held.interval]


def tet_values(held: Held, name: str) -> np.ndarray:
    return np.linalg.norm(held.arrays[name.removesuffix("_magnitude")], axis=1)


def probe_at(held: Held, found, i) -> dict:
    """The values at a found point beside the temperature: steady (``i`` None), of the interval that ends at study
    time ``i``, or of every interval ("all")."""
    t, bary = found.tetrahedron, found.barycentric
    potential = held.electric_potential[..., np.asarray(held.mesh.tets)[t]]
    if i is not None:
        from .heat3d_transient import interpolate
        rows = potential if i == "all" else potential[max(i - 1, 0):i]
        series = [interpolate(bary, row) for row in rows]
        if i == "all":
            return {"electric_potential": {"values": series, "unit": "V", "time_axis": "time[1:]"}}
        return {"electric_potential": w.quantity(series[0], "V")} if series else {}
    out = {"electric_potential": w.quantity(bary @ potential, "V")}
    for name, unit in (("current_density", "A/m^2"), ("heat_flux", "W/m^2")):
        vector = held.arrays[name][t]
        out[name] = {"value": vector.tolist(), "unit": unit}
        out[f"{name}_magnitude"] = w.quantity(np.linalg.norm(vector), unit)
    return out


def record_ranges(fields: dict) -> dict:
    out = {}
    for name, values in fields.items():
        out.update(w.ranges(name, values, FIELDS[name][1]))
    return out


def field_of(value) -> str:
    if value is None:
        return "temperature"
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
