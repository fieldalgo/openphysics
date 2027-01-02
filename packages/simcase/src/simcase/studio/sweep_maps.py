# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The distributions of a solved point of a sweep, for the sweep page to draw.

Everything is read from the files that the run wrote: the arrays of ``<physics>/fields.npz`` and, from its
``summary.json``, their units, places and components. Nothing is solved or interpolated. A value goes to the page as the
float32 of the stored one, and the ends of the colour scale as float64. A vector has its components and their magnitude.
Of a 3D body the page gets the outer surface, as the workspace does (``multiphysics_chain3d``).

``FIELDS`` are the arrays that are drawn. A mode field is not among them: its size and sign are arbitrary, so the same
colours would mean nothing from one point to the next.
"""
from __future__ import annotations

import hashlib
import json
import threading
from collections import OrderedDict
from pathlib import Path

import numpy as np

from . import multiphysics_chain3d as chain3d

FIELDS = ("temperature", "heat_flux", "electric_potential", "current_density", "joule_power_density", "displacement",
          "von_mises_stress", "stress", "stress_zz", "refractive_index")
#: where an array's values lie, by the words of ``field_locations``
NODES = frozenset({"nodes", "p2_nodes_then_edge_midpoints"})
CELLS = frozenset({"triangles", "triangle_centroids", "tetrahedra", "tetrahedron_centroids", "study_points_triangles"})
#: the largest plane mesh that is drawn
LIMIT_TRIANGLES = 500_000


class NoMap(Exception):
    """Why there is nothing to draw: ``reason`` and its numbers, for which the page has the words."""

    def __init__(self, reason: str, **more):
        super().__init__(reason)
        self.body = {"detail": reason, "reason": reason, **more}


def _summary(folder: Path) -> dict:
    return json.loads((folder / "summary.json").read_text(encoding="utf-8"))


def _physics(point: Path, name: str) -> Path:
    """The folder of a physics in that of a point, out of the folder's own listing."""
    found = next((p for p in point.iterdir() if p.name == name and (p / "fields.npz").is_file()), None)
    if found is None:
        raise NoMap("none")
    return found


def _components(summary: dict, name: str) -> list:
    """``[(id, component)]`` of an array: one without components; a vector's and its magnitude; of a symmetric 3D tensor six."""
    labels = (summary.get("field_components") or {}).get(name)
    if not labels:
        return [(name, None)]
    if len(labels) == 9:
        labels = [labels[3 * r + c] for r, c in chain3d.TENSOR]
    elif name != "stress":
        labels = [*labels, "magnitude"]
    return [(f"{name}.{label}", label) for label in labels]


def listing(point: Path) -> dict:
    """``{physics: [{"id", "name", "component", "unit"}]}``: what can be drawn of each physics that saved its arrays."""
    out = {}
    for folder in sorted(p.parent for p in point.glob("*/fields.npz")):
        summary = _summary(folder)
        places, units = summary.get("field_locations") or {}, summary.get("field_units") or {}
        out[folder.name] = [{"id": key, "name": name, "component": component, "unit": units.get(name, "1")}
                            for name in FIELDS if places.get(name) in NODES | CELLS for key, component in _components(summary, name)]
    return {name: fields for name, fields in out.items() if fields}


def _values(folder: Path, key: str, nodes: int | None = None):
    """``(the field's entry, its values, whether they are at the nodes)`` for an ``id`` of ``listing``."""
    summary = _summary(folder)
    for name in FIELDS:
        place = (summary.get("field_locations") or {}).get(name)
        for found, component in _components(summary, name) if place in NODES | CELLS else ():
            if found != key:
                continue
            with np.load(folder / "fields.npz") as arrays:
                values = np.asarray(arrays[name])
                if place.startswith("p2_"):            # the corners come first, then the middles of the edges
                    values = values[:len(arrays["node_coordinates"])]
            if place.startswith("study_points"):
                values = values[0]                     # a point of this sweep has one
            if np.iscomplexobj(values):
                values = values.real
            labels = (summary.get("field_components") or {}).get(name)
            if component == "magnitude":
                values = np.linalg.norm(values, axis=1)
            elif component is not None:
                values = values.reshape(len(values), -1)[:, list(labels).index(component)]
            return ({"id": key, "name": name, "component": component, "unit": summary["field_units"].get(name, "1")},
                    np.asarray(values, dtype=float), place in NODES)
    raise NoMap("none")


class _Solid:
    """A saved mesh of tetrahedra with what ``multiphysics_chain3d.Surface`` asks of one. Its outer faces are named by the
    side that they look to, which is how the view shades them."""

    def __init__(self, nodes, tets, regions):
        self.nodes, self.tets, self.regions, self.num_tets = nodes, tets, regions, len(tets)
        self.region_names = [f"region {i}" for i in range(int(regions.max()) + 1)]
        # the face across from each corner, and that corner
        faces = tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3)
        across = tets.reshape(-1)
        _, first, count = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
        outer = np.sort(first[count == 1])
        faces, across = faces[outer], across[outer]
        a, b, c = (nodes[faces[:, k]] for k in range(3))
        normal = np.cross(b - a, c - a)
        inward = np.einsum("ij,ij->i", normal, nodes[across] - a) > 0
        faces[inward] = faces[inward][:, [0, 2, 1]]
        normal[inward] *= -1
        axis = np.argmax(np.abs(normal), axis=1)
        side = 2 * axis + (normal[np.arange(len(faces)), axis] < 0)
        self._faces = faces
        self.tagged_faces = {f"{'+-'[k % 2]}{'xyz'[k // 2]}": faces[side == k] for k in range(6) if np.any(side == k)}

    def outward_boundary_faces(self):
        return self._faces


class _Mesh:
    """The mesh of a physics as the page draws it, and how its arrays become the drawn values."""

    def __init__(self, folder: Path):
        with np.load(folder / "fields.npz") as arrays:
            self.nodes = np.asarray(arrays["node_coordinates"], dtype=float)
            self.solid = "tetrahedra" in arrays.files
            cells = np.asarray(arrays["tetrahedra" if self.solid else "triangles"], dtype=np.int64)
            regions = next((np.asarray(arrays[n], dtype=np.int64) for n in ("tetrahedron_regions", "triangle_regions", "regions")
                            if n in arrays.files), np.zeros(len(cells), dtype=np.int64))
        self.cells = cells
        if self.solid:
            solid = _Solid(self.nodes, cells, regions)
            count = len(solid.outward_boundary_faces())
            if count > chain3d.LIMIT_SURFACE_TRIANGLES:
                raise NoMap("too_large", triangles=count, limit=chain3d.LIMIT_SURFACE_TRIANGLES)
            self.surface = chain3d.Surface(solid)
            self.payload = chain3d._mesh(solid, self.surface)
        else:
            if len(cells) > LIMIT_TRIANGLES:
                raise NoMap("too_large", triangles=len(cells), limit=LIMIT_TRIANGLES)
            self.payload = {"dimension": 2, "node_count": len(self.nodes), "triangle_count": len(cells),
                            "nodes": chain3d._b64(self.nodes, "<f8"), "triangles": chain3d._b64(cells, "<u4"),
                            "outline": chain3d._b64(_outline(cells, regions), "<u4")}

    def shown(self, values, nodal: bool):
        if not self.solid:
            return values
        return values[self.surface.nodes if nodal else self.surface.owner]


def _outline(triangles, regions):
    """The edges of the body and those between two regions."""
    edges = np.sort(triangles[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    of = np.repeat(regions, 3)
    order = np.lexsort((edges[:, 1], edges[:, 0]))
    edges, of = edges[order], of[order]
    same = np.all(edges[1:] == edges[:-1], axis=1)
    paired = np.r_[False, same] | np.r_[same, False]
    between = np.r_[same & (of[1:] != of[:-1]), False]
    return edges[~paired | between]


class Maps:
    """The distributions of the kept sweeps. A few meshes are held, as the points of a sweep share theirs, and the two ends
    of every field that was asked for."""

    HELD = 4

    def __init__(self):
        self._lock, self._meshes, self._ends = threading.Lock(), OrderedDict(), {}

    def _mesh(self, folder: Path) -> tuple[str, _Mesh]:
        with np.load(folder / "fields.npz") as arrays:
            sink = hashlib.sha256()
            for name in ("node_coordinates", "tetrahedra", "triangles", "tetrahedron_regions", "triangle_regions", "regions"):
                if name in arrays.files:
                    sink.update(f"{name}{arrays[name].shape}".encode())
                    sink.update(arrays[name].tobytes())
        key = sink.hexdigest()[:32]
        with self._lock:
            if key in self._meshes:
                self._meshes.move_to_end(key)
                return key, self._meshes[key]
        mesh = _Mesh(folder)
        with self._lock:
            self._meshes[key] = mesh
            while len(self._meshes) > self.HELD:
                self._meshes.popitem(last=False)
        return key, mesh

    def mesh(self, point: Path, physics: str) -> dict:
        key, mesh = self._mesh(_physics(point, physics))
        return {"key": key, "mesh": mesh.payload}

    def _both(self, point: Path, physics: str, key: str):
        folder = _physics(point, physics)
        entry, values, nodal = _values(folder, key)
        mesh_key, mesh = self._mesh(folder)
        shown = mesh.shown(values, nodal)
        known = np.isfinite(shown)
        ends = (float(shown[known].min()), float(shown[known].max())) if known.any() else None
        return mesh_key, entry, shown, nodal, ends

    def field(self, points: list[Path], point: Path, physics: str, key: str) -> dict:
        """The drawn values of a field at ``point``, its two ends there and its two ends over all ``points``, the solved ones."""
        mesh_key, entry, shown, nodal, ends = self._both(point, physics, key)
        every = []
        for other in points:
            at = (str(other), physics, key)
            if at not in self._ends:
                try:
                    self._ends[at] = ends if other == point else self._both(other, physics, key)[4]
                except (NoMap, OSError, KeyError, ValueError):       # a point that has no such array has no end of it
                    self._ends[at] = None
            if self._ends[at] is not None:
                every.append(self._ends[at])
        if ends is None or not every:
            raise NoMap("none")
        return {"mesh": mesh_key, "field": {
            **entry, "location": "node" if nodal else "element", "values": chain3d._b64(shown, "<f4"),
            "surface": {"min": ends[0], "max": ends[1]}},
            "every": {"min": min(e[0] for e in every), "max": max(e[1] for e in every), "points": len(every)}}

    def forget(self, run: Path) -> None:
        """A run that goes on or is removed: its points can have other values under the same names."""
        for at in [a for a in list(self._ends) if Path(a[0]).is_relative_to(run)]:
            self._ends.pop(at, None)
