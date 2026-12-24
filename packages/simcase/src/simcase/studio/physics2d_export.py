# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Field export of the 2D physics page: a finished run's full-precision arrays as VTU or CSV.

The values are exactly ``simcase.run(document).arrays()`` (float64 and the arrays' own integer types), never the
record's float32 fields. A run's arrays reach the export in one of two ways:

- a **result** object (``arrays()``, ``summary()``), as a Python caller holds it;
- a **snapshot**: the run's child process writes the arrays, with ``field_layout`` and ``metadata_json`` (the
  ``fields.npz`` content, the summary as compact JSON), to an uncompressed npz with ``write_snapshot``. The file is
  written as ``<name>.part`` and renamed with ``os.replace``. Above ``ARRAYS_BYTES``, or with less than twice its
  size free on the disk (``shutil.disk_usage``), no file is kept and the export refuses (``size``). The export
  loads one array at a time (``allow_pickle=False``) and first compares each array's SHA-256 with the record's
  ``result_sha256``; a mismatch is refused (``digest``) and no bytes are written.

Snapshots live in a directory made by ``make_directory``: ``tempfile.mkdtemp`` (mode 0700) named ``PREFIX`` and the
server's process id. ``remove_stale_directories`` removes, at start-up, only the directories with that prefix whose
process is gone (a server that crashed), and nothing else.

**Layout.** Each adapter module names what each of its arrays is in ``EXPORT = {type: {array: (role, axis,
components)}}``; a new adapter adds its own entry. Every array of the result must be in the table and agree with
the summary's ``field_locations`` and ``field_time_axes`` (``check_table``), or the export fails. Roles:

- ``points`` (the vertex coordinates), ``cells`` (the triangles), ``midpoints`` (the P2 edges), ``region``
  (``triangle_regions``, cell data ``region``), ``axis`` (the instants, ``time``);
- ``point`` (point data at the vertices, or at the vertices and the edge midpoints), ``cell`` (one per triangle),
  ``domain`` (one value per instant, the CSV ``domain`` table);
- a second mesh (conjugate heat's fluid): ``flow_cells``, ``flow_map`` (the fluid vertex's region vertex),
  ``flow_midpoints`` and ``flow_point``;
- ``set``: an array over a set of the mesh's entities that is neither its vertices nor its triangles (contact's
  ``contact_nodes``, the ``prescribed_dofs``; ``SET_LOCATIONS``): FieldData arrays of the VTU, as they are, and the
  CSV table named by the location, one row per entry.

``axis`` is None (static), ``"time"`` (one per instant), ``"time[1:]"`` (one per instant after the first: no value at
instant 0, ``a[k - 1]`` at instant k), ``"points"`` (one per bias point), ``"frequency"`` (one per frequency of the
``requested_frequencies`` array: an acoustic run) or ``"last"`` (the last instant's only).
``components`` is None, ``"vector"`` (two components: a VTU vector with a third component 0, CSV columns
``name_<c>``) or ``"split"`` (each component its own array ``name_<c>``, in the VTU and the CSV); the component
names are the summary's ``field_components``. A complex array (a frequency-domain field) is written as its parts:
``"complex"`` gives ``name_re`` and ``name_im`` (float64, the summary's ``time_convention``), ``"complex_level"`` adds
``name_level`` (dB re 20 µPa rms of the amplitude |a|, 20 log10(|a| / (√2 · 20 µPa)); NaN where |a| = 0: the one
value the export computes), and ``"complex_vector"`` gives the two parts as vectors.

**Mesh.** The points are (x, y, 0), or (r, z, 0) for an axisymmetric run. A mesh with an array at its vertices and
edge midpoints (``p2_nodes_then_edge_midpoints``) has VTK quadratic triangles (22): the vertices, then each
``edges`` midpoint 0.5 (a + b) in that order, the cells' midpoints found by vertex pair in VTK's order (0, 1),
(1, 2), (2, 0); otherwise linear triangles (5). A vertex-only array on a quadratic mesh holds the edge's vertex
mean at the midpoints in the VTU (the same P1 field; -1 for an integer array) and nothing in the CSV. After the
triangles come one line (3) per edge of the record's ``mesh.boundary``, name by name in sorted order. Cell data
``region`` is ``triangle_regions`` and -1 on the lines; ``boundary`` is the index of the line's name in
``conventions.boundary_names`` and -1 on the triangles; triangle arrays are NaN on the lines.

**Writers.** ``vtu`` writes through ``simcase.export.write_vtu`` with the ``units`` and ``conventions`` FieldData
(array names bare, as every simcase VTU has them): one instant, or every instant of the result as a ZIP of
``fields_<k>.vtu`` and ``fields.pvd`` (a fixed time in the ZIP, so the same run gives the same bytes). Conjugate
heat is a ZIP of ``heat.vtu`` (the region mesh) and ``flow.vtu`` (the fluid mesh). ``csv`` writes the ``nodes``,
``triangles``, ``domain`` or a set's table (RFC 4180, ``\\n`` line ends, numbers as Python's ``repr``, which ``float()``
reads back to the same double, NaN, inf and -0.0 included; headers ``name [unit]``; an empty cell is no value at
the instant). Each answers ``(file name, media type, bytes)`` or raises ``ExportRefused`` (``body()``:
``{detail, code: "E-EXPORT", reason, path}``).
"""
from __future__ import annotations

import csv as csv_module
import hashlib
import io
import json
import os
import re
import shutil
import tempfile
import time
import zipfile
from collections.abc import Mapping
from pathlib import Path

import numpy as np

#: the snapshot directory's name: PREFIX, the server's process id, "-", mkdtemp's random part
PREFIX = "openphysics-p2d-"
_STALE = re.compile(re.escape(PREFIX) + r"(\d+)-[A-Za-z0-9_]+\Z")
#: the most bytes of full arrays a run's snapshot keeps (decimal megabytes, as the record's bound)
ARRAYS_BYTES = 256_000_000
#: the largest export, estimated before anything is written
EXPORT_BYTES = 512_000_000
#: a snapshot needs this many times its size free on its disk
FREE_FACTOR = 2
CODE = "E-EXPORT"
MESHIO = "Install simcase[export] (meshio) to export results as VTU."
DIGEST = "The kept arrays do not match this run's result_sha256; run again to export."
FROM_PYTHON = "export them from Python: simcase.run(document).arrays()"
TABLES = ("nodes", "triangles", "domain")
#: the locations of a set's arrays (role ``set``): each its own CSV table, FieldData arrays in the VTU
SET_LOCATIONS = ("contact_nodes", "prescribed_dofs")
#: npz members a snapshot adds beside the arrays
EXTRA = ("field_layout", "metadata_json")
ROLES = ("points", "cells", "midpoints", "region", "axis", "point", "cell", "domain",
         "flow_cells", "flow_map", "flow_midpoints", "flow_point", "set")
AXES = (None, "time", "time[1:]", "points", "frequency", "last")
COMPLEX = ("complex", "complex_level", "complex_vector")
COMPONENTS = (None, "vector", "split", "rows") + COMPLEX
#: the reference of a complex array's level (``complex_level``): 20 µPa rms, the amplitude over √2
LEVEL_REFERENCE_RMS = 20e-6
LEVEL_NOTE = "20 log10(|a| / (sqrt(2) 20 uPa)): dB re 20 uPa rms of the amplitude |a|; NaN where |a| = 0"
#: the location families of the summary's field_locations each role may have
_ROLE_LOCATIONS = {"points": ("nodes",), "cells": ("triangle_connectivity",), "midpoints": ("edge_connectivity",),
                   "region": ("triangles",), "axis": ("",), "point": ("nodes", "vertices", "p2_nodes_then_edge_midpoints"),
                   "cell": ("triangles", "triangle_centroids"), "domain": ("", "domain"),
                   "flow_cells": ("flow_triangle_connectivity",), "flow_map": ("flow_nodes",),
                   "flow_midpoints": ("flow_edge_connectivity",),
                   "flow_point": ("flow_nodes", "flow_p2_nodes_then_edge_midpoints"), "set": SET_LOCATIONS}
P2 = "p2_nodes_then_edge_midpoints"
VERTEX_MEAN = "the edge's vertex mean at the midpoints (the same P1 field drawn on the quadratic cells)"
VECTOR_NOTE = "a two-component vector of the result, written with a third component 0"


class ExportRefused(Exception):
    """A refusal of an export: ``status`` (HTTP), ``detail``, ``reason`` and ``path`` (or None)."""

    def __init__(self, status, detail, reason, path=None):
        super().__init__(detail)
        self.status, self.detail, self.reason, self.path = status, detail, reason, path

    def body(self) -> dict:
        out = {"detail": self.detail, "code": CODE, "reason": self.reason}
        if self.path is not None:
            out["path"] = self.path
        return out


def _mb(n) -> str:
    return f"{n / 1e6:.3g}"


# ----------------------------------------------------------------------------- the snapshot directory

def make_directory(base=None) -> Path:
    """A new 0700 directory for this server's snapshots: ``<base>/openphysics-p2d-<pid>-<random>``."""
    return Path(tempfile.mkdtemp(prefix=f"{PREFIX}{os.getpid()}-", dir=base))


def _alive(pid) -> bool:
    if pid == os.getpid():
        return True
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:            # another user's process: alive
        return True
    except OverflowError:
        return False
    return True


def remove_stale_directories(base=None) -> list:
    """Remove the snapshot directories under ``base`` (the temporary directory) named ``PREFIX<pid>-...`` whose
    process is gone; nothing else (not another prefix, not a file or a link, not a live process's, not another
    user's). Returns the removed paths. A process id taken again by a later process keeps its directory."""
    base = Path(tempfile.gettempdir() if base is None else base)
    removed = []
    try:
        entries = list(os.scandir(base))
    except OSError:
        return removed
    for entry in entries:
        found = _STALE.match(entry.name)
        if not found or not entry.is_dir(follow_symlinks=False):
            continue
        try:
            if entry.stat(follow_symlinks=False).st_uid != os.getuid():
                continue
        except OSError:
            continue
        if _alive(int(found.group(1))):
            continue
        shutil.rmtree(entry.path, ignore_errors=True)
        if not os.path.lexists(entry.path):
            removed.append(Path(entry.path))
    return removed


# ----------------------------------------------------------------------------- the snapshot

def _size_refusal(size, free=None, error=None) -> dict:
    if error is not None:
        detail = f"This run's full arrays ({_mb(size)} MB) could not be kept ({error}); {FROM_PYTHON}"
    elif free is None:
        detail = f"This run's full arrays ({_mb(size)} MB) are over the {_mb(ARRAYS_BYTES)} MB Studio keeps; {FROM_PYTHON}"
    else:
        detail = (f"This run's full arrays ({_mb(size)} MB) need {FREE_FACTOR} times their size free to be kept, and "
                  f"the disk of Studio's temporary files has {_mb(free)} MB free; {FROM_PYTHON}")
    return ExportRefused(409, detail, "size").body()


def metadata_text(summary) -> str:
    """The ``metadata_json`` of ``fields.npz``: the summary as compact JSON with sorted keys."""
    return json.dumps(summary, sort_keys=True, separators=(",", ":"), allow_nan=False, default=float)


def arrays_of(result) -> dict:
    """A result's arrays: ``arrays()``, or a mechanics result's ``fields`` (the same saved arrays)."""
    if callable(getattr(result, "arrays", None)):
        return result.arrays()
    fields = result.fields
    return fields() if callable(fields) else fields


def write_snapshot(result, path) -> dict:
    """Write ``result.arrays()``, ``field_layout`` and ``metadata_json`` to the uncompressed npz ``path`` (through
    ``path.part`` and ``os.replace``). Answers ``{"path", "bytes", "seconds"}``, or ``{"refused": body}`` with
    reason ``size`` when the arrays are over ``ARRAYS_BYTES``, the disk has less than ``FREE_FACTOR`` times their
    size free, or the write fails; then no file is kept."""
    start = time.monotonic()
    path = Path(path)
    arrays = arrays_of(result)
    clash = sorted(set(arrays) & set(EXTRA))
    if clash:
        raise ValueError(f"an array is named {clash[0]!r}, which the snapshot keeps for itself")
    size = sum(int(np.asarray(v).nbytes) for v in arrays.values())
    if size > ARRAYS_BYTES:
        return {"refused": _size_refusal(size)}
    free = shutil.disk_usage(path.parent).free
    if free < FREE_FACTOR * size:
        return {"refused": _size_refusal(size, free=free)}
    summary = result.summary()
    layout = getattr(result, "field_layout", None) or summary.get("field_layout")
    part = path.with_name(path.name + ".part")
    try:
        with open(part, "xb") as stream:
            np.savez(stream, **arrays, field_layout=np.str_(layout), metadata_json=np.str_(metadata_text(summary)))
        os.replace(part, path)
    except OSError as exc:
        for p in (part, path):
            try:
                p.unlink()
            except FileNotFoundError:
                pass
        return {"refused": _size_refusal(size, error=exc.strerror or type(exc).__name__)}
    return {"path": str(path), "bytes": path.stat().st_size, "seconds": time.monotonic() - start}


def remove_snapshot(path) -> None:
    """Delete a snapshot (and a ``.part`` left beside it), if they exist."""
    path = Path(path)
    for p in (path, path.with_name(path.name + ".part")):
        try:
            p.unlink()
        except FileNotFoundError:
            pass


def digest(array) -> str:
    """The SHA-256 of an array as the adapters' ``digests`` hash it (C order, native type)."""
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


class _Lazy(Mapping):
    """The arrays of an open npz, each loaded on first use and kept for this export."""

    def __init__(self, archive, names):
        self.archive, self.names, self.loaded = archive, list(names), {}

    def __getitem__(self, name):
        if name not in self.names:
            raise KeyError(name)
        if name not in self.loaded:
            self.loaded[name] = self.archive[name]
        return self.loaded[name]

    def __iter__(self):
        return iter(self.names)

    def __len__(self):
        return len(self.names)


class _Source:
    def __init__(self, arrays, summary, archive=None):
        self.arrays, self.summary, self.archive = arrays, summary, archive

    def close(self):
        if self.archive is not None:
            self.archive.close()


def _expected(record) -> dict:
    expected = record.get("result_sha256") if isinstance(record, dict) else None
    if not isinstance(expected, dict) or not expected:
        raise ExportRefused(409, DIGEST, "digest")
    return expected


def _open(source, record) -> _Source:
    """The arrays and the summary of a result, a snapshot path, or ``write_snapshot``'s answer, checked against the
    record's ``result_sha256`` (every array, one at a time)."""
    if isinstance(source, dict):
        if "refused" in source:
            refused = source["refused"]
            raise ExportRefused(409, refused["detail"], refused.get("reason", "size"), refused.get("path"))
        source = source["path"]
    expected = _expected(record)
    if isinstance(source, (str, os.PathLike)):
        try:
            archive = np.load(source, allow_pickle=False)
        except (OSError, ValueError) as exc:
            raise ExportRefused(409, DIGEST, "digest") from exc
        try:
            names = [n for n in archive.files if n not in EXTRA]
            if sorted(names) != sorted(expected) or any(n not in archive.files for n in EXTRA):
                raise ExportRefused(409, DIGEST, "digest")
            for name in names:                              # one array at a time, not kept
                if digest(archive[name]) != expected[name]:
                    raise ExportRefused(409, DIGEST, "digest")
            summary = json.loads(str(archive["metadata_json"]))
        except ExportRefused:
            archive.close()
            raise
        except Exception as exc:          # noqa: BLE001 - a damaged member reads as a digest mismatch
            archive.close()
            raise ExportRefused(409, DIGEST, "digest") from exc
        return _Source(_Lazy(archive, names), summary, archive)
    arrays = arrays_of(source)
    if sorted(arrays) != sorted(expected) or any(digest(v) != expected[k] for k, v in arrays.items()):
        raise ExportRefused(409, DIGEST, "digest")
    return _Source(arrays, source.summary())


# ----------------------------------------------------------------------------- the table

def _adapter(record):
    from .physics2d_runs import ADAPTERS
    import importlib
    adapter_id = record.get("adapter")
    if adapter_id not in ADAPTERS:
        raise ValueError(f"the record's adapter {adapter_id!r} is not a 2D physics adapter")
    return importlib.import_module(ADAPTERS[adapter_id])


def table_of(record) -> dict:
    """The adapter's ``EXPORT`` entry for the record's type."""
    a = _adapter(record)
    tables = getattr(a, "EXPORT", None) or {}
    if record.get("kind") not in tables:
        raise ValueError(f"the {a.ID} adapter has no export table for {record.get('kind')!r}")
    table = tables[record["kind"]]
    return table(record) if callable(table) else table      # a type whose arrays differ steady and in time


#: the locations of an axis array itself (one value per instant): its prefix is "times"
AXIS_LOCATIONS = ("times", "requested_times", "load_steps", "requested_frequencies")


def _family(location):
    """(axis prefix, family) of a field_locations entry: ``times_p2_...`` -> ("times", "p2_..."); ``times`` alone
    (one value per instant: the axis itself, or a domain value) -> ("times", ""). A load path's ``load_steps`` and
    ``load_steps_<family>`` read as ``times``; ``requested_times`` and ``requested_frequencies`` (an axis array
    named by what the document asked for) as ``times`` alone."""
    if location in AXIS_LOCATIONS:
        return "times", ""
    for prefix, as_prefix in (("times", "times"), ("load_steps", "times"), ("points", "points")):
        if location.startswith(prefix + "_"):
            return as_prefix, location[len(prefix) + 1:]
    return None, location


def _part(name, suffix):
    """The exported name of one component: ``name_<suffix>``, or the component's own name when it already starts
    with the array's (fracture's ``stress_xx`` of ``stress``)."""
    return suffix if str(suffix).startswith(name + "_") else f"{name}_{suffix}"


def _expected_axis(axes, name):
    """The table's axis for an array the summary's ``field_time_axes`` names: "time[1:]" for an axis after the first
    instant, otherwise "time" (one per instant, whatever the axis array is called: time, load_factor)."""
    return "time[1:]" if str(axes.get(name, "")).endswith("[1:]") else "time"


def check_table(table, names, summary) -> None:
    """Every array is in the table; each entry's role, axis and components agree with the summary's
    ``field_locations``, ``field_time_axes`` and ``field_components``. ``ValueError`` naming the first that does
    not."""
    locations = summary.get("field_locations") or {}
    axes = summary.get("field_time_axes") or {}
    components = summary.get("field_components") or {}
    shapes = summary.get("field_shapes") or {}
    unmapped = sorted(n for n in names if n not in table)
    if unmapped:
        raise ValueError(f"the export table does not map the arrays {', '.join(unmapped)}")
    for name in names:
        role, axis, comps = table[name]
        if role not in ROLES or axis not in AXES or comps not in COMPONENTS:
            raise ValueError(f"{name}: ({role!r}, {axis!r}, {comps!r}) is not an export entry")
        prefix, family = _family(locations.get(name, ""))
        if family not in _ROLE_LOCATIONS[role]:
            raise ValueError(f"{name}: role {role} does not fit its location {locations.get(name)!r}")
        if role == "axis":
            if axis is not None or prefix is None:
                raise ValueError(f"{name}: the axis array is static and located at the instants")
            continue
        if axis == "frequency":            # one per requested frequency: the location has no axis of its own
            freq = [n for n in names if locations.get(n) == "requested_frequencies"]
            if prefix is not None or not freq:
                raise ValueError(f"{name}: axis 'frequency' without a requested_frequencies array, or at a location "
                                 f"with its own axis {locations.get(name)!r}")
            if shapes.get(name) and shapes.get(freq[0]) and shapes[name][0] != shapes[freq[0]][0]:
                raise ValueError(f"{name}: shape {shapes[name]} is not one per frequency ({shapes[freq[0]][0]})")
        elif prefix == "times" or (prefix is None and name in axes):
            # an axis in the location (times_nodes), or a location without one whose time axis the summary gives
            if axis != _expected_axis(axes, name):
                raise ValueError(f"{name}: axis {axis!r}, the summary's time axis is {axes.get(name, 'time')!r}")
        elif prefix == "points":
            if axis != "points":
                raise ValueError(f"{name}: axis {axis!r} for a location per point {locations[name]!r}")
        elif axis not in (None, "last") and role != "axis":
            raise ValueError(f"{name}: axis {axis!r} for a location without an axis {locations.get(name)!r}")
        if comps in COMPLEX:              # the parts of a complex array, not the summary's components
            if comps == "complex_vector" and shapes.get(name) and shapes[name][-1] != 2:
                raise ValueError(f"{name}: a complex vector has two components, its shape is {shapes[name]}")
            continue
        if role in ("point", "cell", "flow_point", "domain", "set"):
            if comps is None and name in components:
                raise ValueError(f"{name}: components {components[name]} without a component rule")
            if comps is not None and comps != "rows" and name not in components:
                raise ValueError(f"{name}: a component rule {comps!r} for an array without components")
            if comps == "vector" and len(components[name]) != 2:
                raise ValueError(f"{name}: a vector has two components, the summary gives {components[name]}")
            shape = shapes.get(name)
            if comps in ("vector", "split") and shape is not None and shape[-1] != len(components[name]):
                raise ValueError(f"{name}: shape {shape} does not end in its {len(components[name])} components")
            if comps == "rows" and name in components and shape is not None and shape[-2] != len(components[name]):
                raise ValueError(f"{name}: shape {shape} does not hold its {len(components[name])} rows before the points")


# ----------------------------------------------------------------------------- instants

def _axis(source, record, table):
    """The result's axis: None, or {"name", "unit", "values" (float64)}, and from an adapter's ``export_axis``
    optionally "at" ({index: extra conventions of that instant}) and "integer" (the CSV writes the values as integers)."""
    names = [n for n in table if n in source.arrays]
    axes = {table[n][1] for n in names} - {None}
    a = _adapter(record)
    if hasattr(a, "export_axis"):
        return a.export_axis(source.summary, source.arrays)
    axis_arrays = [n for n in names if table[n][0] == "axis"]
    if axis_arrays:
        name = axis_arrays[0]
        unit = (source.summary.get("field_units") or {}).get(name)
        return {"name": name, "unit": unit, "values": np.asarray(source.arrays[name], dtype=np.float64)}
    if axes - {"last"}:
        raise ValueError(f"the export table gives an axis {sorted(axes - {'last'})} and no axis array")
    return None


def record_instants(record) -> list | None:
    """The record's instants as the record gives them: ``time.values``, or the indices of ``sweep.points`` (or
    ``path.points``); None for a run without instants."""
    if isinstance(record.get("sweep"), dict):
        return [p["index"] for p in record["sweep"]["points"]]
    if isinstance(record.get("path"), dict) and "points" in record["path"]:
        return [p["index"] for p in record["path"]["points"]]
    if isinstance(record.get("time"), dict):
        return list(record["time"]["values"])
    if isinstance(record.get("frequency"), dict):
        return list(record["frequency"]["values"])
    return None


def result_index(record, k, axis) -> int:
    """The result's index of the record's instant ``k``: the index given by a sweep's (or a path's) point, or the
    one instant of the result's axis whose value is exactly the record's time."""
    a = _adapter(record)
    if hasattr(a, "result_index"):
        return int(a.result_index(record, k))
    instants = record_instants(record)
    if isinstance(record.get("time"), dict) or isinstance(record.get("frequency"), dict):
        found = np.flatnonzero(axis["values"] == float(instants[k]))
        if len(found) != 1:
            raise ValueError(f"the record's instant {instants[k]!r} is not exactly one instant of the result")
        return int(found[0])
    return int(instants[k])


def _time_index(record, time_index, axis):
    """The result index of ``time_index`` (None: every instant), or ``ExportRefused`` at ``/time_index``."""
    instants = record_instants(record)
    if instants is None or axis is None:
        if time_index is None or (type(time_index) is int and time_index == -1):
            return None
        raise ExportRefused(400, f"time_index: -1 or nothing for this run, which has no instants, got {time_index!r}",
                            "time_index", "/time_index")
    if time_index is None:
        return "all"
    n = len(instants)
    if type(time_index) is not int or not 0 <= time_index < n:
        raise ExportRefused(400, f"time_index: an integer from 0 to {n - 1} for this run, got {time_index!r}",
                            "time_index", "/time_index")
    return result_index(record, time_index, axis)


# ----------------------------------------------------------------------------- the meshes

def _u4(text, width):
    import base64
    return np.frombuffer(base64.b64decode(text), dtype="<u4").astype(np.int64).reshape(-1, width)


def _midpoint_columns(tris, edges, n):
    """(T, 3) the index (n + edge) of each triangle's edge midpoints in VTK's order (0, 1), (1, 2), (2, 0)."""
    edges = np.asarray(edges, dtype=np.int64)
    lo, hi = edges.min(axis=1), edges.max(axis=1)
    keys = lo * (n + 1) + hi
    order = np.argsort(keys, kind="stable")
    sorted_keys = keys[order]
    out = np.empty((len(tris), 3), dtype=np.int64)
    for c, (i, j) in enumerate(((0, 1), (1, 2), (2, 0))):
        a, b = tris[:, i], tris[:, j]
        want = np.minimum(a, b) * (n + 1) + np.maximum(a, b)
        at = np.searchsorted(sorted_keys, want)
        at = np.minimum(at, len(sorted_keys) - 1)
        if len(sorted_keys) == 0 or not np.array_equal(sorted_keys[at], want):
            raise ValueError("a triangle's edge is not in the result's edges")
        out[:, c] = n + order[at]
    return out


class _Mesh:
    """One mesh of an export: points (vertices, then midpoints when quadratic), triangles, boundary lines."""

    def __init__(self, coordinates, tris, edges, quadratic, lines, names):
        self.n = len(coordinates)
        self.tris = np.asarray(tris, dtype=np.int64)
        self.edges = None if edges is None else np.asarray(edges, dtype=np.int64)
        self.quadratic = bool(quadratic)
        coordinates = np.asarray(coordinates, dtype=np.float64)
        #: True when the result's connectivity is quadratic itself, (T, 6) on coordinates that hold the vertices and
        #: then each edge's midpoint (flow in time): used as given once it is checked to be VTK's
        self.full = self.tris.shape[1] == 6
        if self.full:
            if self.edges is None:
                raise ValueError("a quadratic connectivity without its edges")
            nv = int(self.tris[:, :3].max()) + 1
            mid = 0.5 * (coordinates[self.edges[:, 0]] + coordinates[self.edges[:, 1]])
            extent = float(np.ptp(coordinates, axis=0).max()) or 1.0
            if len(coordinates) != nv + len(self.edges) or np.abs(coordinates[nv:] - mid).max(initial=0.0) > 1e-12 * extent:
                raise ValueError("the quadratic connectivity's points are not the vertices, then the edges' midpoints")
            if not np.array_equal(self.tris[:, 3:], _midpoint_columns(self.tris[:, :3], self.edges, nv)):
                raise ValueError("the quadratic connectivity's midpoints are not in VTK's order (0, 1), (1, 2), (2, 0)")
            self.n, self.quadratic, self.cells = nv, True, self.tris
        elif self.quadratic:
            if self.edges is None:
                raise ValueError("a quadratic layout without its edges")
            mid = 0.5 * (coordinates[self.edges[:, 0]] + coordinates[self.edges[:, 1]])
            coordinates = np.concatenate([coordinates, mid])
            self.cells = np.concatenate([self.tris, _midpoint_columns(self.tris, self.edges, self.n)], axis=1)
        else:
            self.cells = self.tris
        self.xy = coordinates
        self.points = np.column_stack([coordinates, np.zeros(len(coordinates))])
        self.tris = self.tris[:, :3]
        self.lines = lines                  # (L, 2)
        self.line_names = names             # (L,) index into the boundary names

    @property
    def count(self):
        return len(self.points)

    def vtu_cells(self):
        out = [("triangle6" if self.quadratic else "triangle", self.cells)]
        if len(self.lines):
            out.append(("line", self.lines))
        return out


def _boundary(record):
    """(sorted names, (L, 2) lines, (L,) name index) of the record's ``mesh.boundary``."""
    boundary = record["mesh"].get("boundary") or {}
    names = sorted(boundary)
    blocks = [_u4(boundary[name], 2) for name in names]
    lines = np.concatenate(blocks) if blocks else np.zeros((0, 2), dtype=np.int64)
    index = np.concatenate([np.full(len(b), i, dtype=np.int64) for i, b in enumerate(blocks)]) if blocks else \
        np.zeros(0, dtype=np.int64)
    return names, lines, index


class _Layout:
    def __init__(self, source, record, table):
        arrays, summary = source.arrays, source.summary
        self.table = {n: table[n] for n in arrays}
        self.summary, self.arrays = summary, arrays
        locations = summary.get("field_locations") or {}
        role_of = {}
        for name, (role, _, _) in self.table.items():
            role_of.setdefault(role, name)
        self.role_of = role_of
        self.p2 = {name for name in arrays if _family(locations.get(name, ""))[1].endswith(P2)}
        self.names, lines, index = _boundary(record)
        x = np.asarray(arrays[role_of["points"]], dtype=np.float64)
        edges = arrays[role_of["midpoints"]] if "midpoints" in role_of else None
        main_p2 = any(self.table[n][0] == "point" for n in self.p2)
        self.main = _Mesh(x, arrays[role_of["cells"]], edges, main_p2, lines, index)
        # the record counts the drawn mesh's nodes: all the result's points, or the vertices of a whole quadratic one
        if record["mesh"].get("node_count", len(x)) not in (len(x), self.main.n):
            raise ValueError("the record's mesh is not the result's")
        if self.main.full:          # every point of the whole quadratic mesh: a P2 array; at its vertices only: P1
            self.p2 |= {n for n, (role, _, _) in self.table.items() if role == "point" and
                        _family(locations.get(n, ""))[1] == "nodes" and np.asarray(arrays[n]).shape[-2 if
                        self.table[n][2] in ("vector", "split") else -1] == len(x)}
        self.coordinates = list(record["mesh"].get("coordinates") or ["x", "y"])
        self.axisymmetric = bool(record["mesh"].get("axisymmetric"))
        self.flow = None
        if "flow_cells" in role_of:
            node = np.asarray(arrays[role_of["flow_map"]], dtype=np.int64)
            flow_p2 = any(self.table[n][0] == "flow_point" for n in self.p2)
            inverse = np.full(len(x), -1, dtype=np.int64)
            inverse[node] = np.arange(len(node))
            ends = inverse[lines].reshape(-1, 2)
            fedges = np.asarray(arrays[role_of["flow_midpoints"]], dtype=np.int64)
            known = {(int(min(a, b)), int(max(a, b))) for a, b in fedges.tolist()}
            # the boundary edges that are edges of the fluid mesh, in its numbering
            keep = np.array([a >= 0 and b >= 0 and (min(a, b), max(a, b)) in known for a, b in ends.tolist()],
                            dtype=bool).reshape(-1)
            self.flow = _Mesh(x[node], arrays[role_of["flow_cells"]], fedges, flow_p2, ends[keep], index[keep])
            self.flow_node = node
            self.flow_inverse = inverse

    def units(self):
        return self.summary.get("field_units") or {}

    def set_of(self, name):
        """The set (its location family, the CSV table's name) of a ``set`` array."""
        return _family((self.summary.get("field_locations") or {}).get(name, ""))[1]

    def sets(self):
        """The sets of the result's ``set`` arrays, in table order."""
        return list(dict.fromkeys(self.set_of(n) for n, (role, _, _) in self.table.items() if role == "set"))

    def components(self, name):
        comps = (self.summary.get("field_components") or {}).get(name)
        if comps is None and self.table[name][2] == "vector":
            comps = self.coordinates
        if comps is None and self.table[name][2] == "rows":        # rows without names: their index
            comps = [str(i) for i in range(np.asarray(self.arrays[name]).shape[-2])]
        return list(comps or [])


def _level(magnitude):
    """dB re 20 µPa rms of an amplitude (NaN where it is 0)."""
    with np.errstate(divide="ignore"):
        out = 20 * np.log10(np.asarray(magnitude, dtype=np.float64) / (np.sqrt(2.0) * LEVEL_REFERENCE_RMS))
    out[~np.isfinite(out)] = np.nan
    return out


def _complex_parts(name, values, comps, unit):
    """[(exported name, float64 values, unit, vector)] of a complex array: its real and imaginary parts and, for
    ``complex_level``, its level."""
    v = np.asarray(values)
    vector = comps == "complex_vector"
    out = [(f"{name}_re", np.ascontiguousarray(v.real, dtype=np.float64), unit, vector),
           (f"{name}_im", np.ascontiguousarray(v.imag, dtype=np.float64), unit, vector)]
    if comps == "complex_level":
        out.append((f"{name}_level", _level(np.abs(v)), "dB", False))
    return out


def _instant(a, axis_kind, j, last):
    """The array's values at result index ``j`` (None: a run without instants); None when it has none there;
    the string "empty" for a ``time[1:]`` array at instant 0."""
    if axis_kind is None or j is None:
        return np.asarray(a)
    if axis_kind == "last":
        return np.asarray(a) if j == last else None
    if axis_kind == "time[1:]":
        return "empty" if j == 0 else np.asarray(a[j - 1])
    return np.asarray(a[j])


def _on_mesh(values, mesh, vertex_only):
    """Point values on a mesh: a vertex-only array on a quadratic mesh gets the edge's vertex mean at the
    midpoints, an integer or boolean array -1 there."""
    if not (mesh.quadratic and vertex_only):
        return values
    e = mesh.edges
    if values.dtype.kind in "biu":
        extra = np.full((len(e),) + values.shape[1:], -1, dtype=np.int64)
        return np.concatenate([values.astype(np.int64), extra])
    return np.concatenate([values, 0.5 * (values[e[:, 0]] + values[e[:, 1]])])


# ----------------------------------------------------------------------------- VTU

def _vtu_value(values):
    if values.dtype == np.bool_:
        return values.astype(np.uint8)
    return values


def _sign(name):
    try:
        from physmat import units as registry
        q = registry.quantity(name)
    except Exception:              # noqa: BLE001 - a name the registry does not know has no sign sentence
        return None
    return q.sign["en"] if q.sign else None


def _frame(layout, mesh, roles, j, last, axis, which):
    """(point_data, cell_data, units, conventions) of one VTU at result index ``j``."""
    point_data, cell_data, units, signs, vertex_mean, vectors, complexes, levels = {}, {}, {}, {}, [], [], [], []
    T, L = len(mesh.cells), len(mesh.lines)
    unit_of = layout.units()
    point_role, = [r for r in roles if r.endswith("point")]
    for name, (role, axis_kind, comps) in layout.table.items():
        if role not in roles:
            continue
        a = layout.arrays[name]
        values = _instant(a, axis_kind, j, last)
        if values is None:
            continue
        if isinstance(values, str):                 # time[1:] at instant 0: NaN
            shape = np.asarray(a).shape[1:]
            values = np.full(shape, np.nan)
        targets, override = [], {}
        if comps in COMPLEX:
            for out_name, v, unit, vector in _complex_parts(name, values, comps, unit_of.get(name)):
                if vector:
                    vectors.append(out_name)
                    v = np.concatenate([v, np.zeros(v.shape[:-1] + (1,))], axis=-1)
                targets.append((out_name, v))
                override[out_name] = unit
                if out_name.endswith("_level"):
                    levels.append(out_name)
            complexes.append(name)
        elif comps == "split":
            for c, suffix in enumerate(layout.components(name)):
                targets.append((_part(name, suffix), values[..., c]))
        elif comps == "rows":              # one array per row (a species, a reaction), each over the points
            for c, suffix in enumerate(layout.components(name)):
                targets.append((_part(name, suffix), values[c]))
        elif comps == "vector":
            vectors.append(name)
            targets.append((name, np.concatenate([values, np.zeros(values.shape[:-1] + (1,))], axis=-1)))
        else:
            targets.append((name, values))
        for out_name, v in targets:
            if role == point_role or role == "flow_map":
                vertex_only = name not in layout.p2
                if vertex_only and mesh.quadratic and v.dtype.kind == "f":
                    vertex_mean.append(out_name)
                point_data[out_name] = _vtu_value(_on_mesh(np.asarray(v), mesh, vertex_only))
            elif role == "region":
                cell_data["region"] = [np.asarray(v, dtype=np.int64), np.full(L, -1, dtype=np.int64)][:1 + bool(L)]
                continue
            else:
                v = _vtu_value(np.asarray(v))
                fill = np.full((L,) + v.shape[1:], np.nan) if v.dtype.kind == "f" else \
                    np.full((L,) + v.shape[1:], -1, dtype=np.int64)
                cell_data[out_name] = [v, fill][:1 + bool(L)]
            unit = override.get(out_name, unit_of.get(name))
            if unit is not None:
                units[out_name] = unit
            if name in unit_of and out_name not in levels:
                sign = _sign(name)
                if sign:
                    signs[out_name] = sign
    if L:
        cell_data["boundary"] = [np.full(T, -1, dtype=np.int64), mesh.line_names.astype(np.int64)]
    conventions = {"coordinates": layout.coordinates, "axisymmetric": layout.axisymmetric,
                   "boundary_names": layout.names, "region_names": list(layout.summary.get("region_names") or []),
                   "mesh": which, "cells": "VTK quadratic triangles (22): the vertices, then the midpoints of the edges "
                   "(0, 1), (1, 2), (2, 0)" if mesh.quadratic else "VTK triangles (5)",
                   "lines": "one line (3) per boundary edge after the triangles; cell data boundary is the index into "
                            "boundary_names (-1 on the triangles), region is -1 on the lines and triangle arrays are "
                            "NaN on them"}
    if signs:
        conventions["sign"] = signs
    if vertex_mean:
        conventions["vertex_mean"] = {n: VERTEX_MEAN for n in vertex_mean}
    if vectors:
        conventions["vectors"] = {n: VECTOR_NOTE for n in vectors}
    if complexes:
        conventions["complex"] = {n: f"{n}_re and {n}_im, the real and imaginary parts" for n in complexes}
        if layout.summary.get("time_convention"):
            conventions["time_convention"] = layout.summary["time_convention"]
    if levels:
        conventions["level"] = {n: LEVEL_NOTE for n in levels}
    if axis is not None and j is not None:
        conventions["instant"] = {"axis": axis["name"], "unit": axis.get("unit"), "index": int(j),
                                  "value": float(axis["values"][j]), **(axis.get("at", {}).get(j, {}) if
                                                                         isinstance(axis.get("at"), dict) else {})}
    field_arrays = {}
    if which != "flow":                 # a set's arrays: FieldData of the main mesh, as they are
        for name, (role, axis_kind, _) in layout.table.items():
            if role != "set":
                continue
            values = _instant(layout.arrays[name], axis_kind, j, last)
            if values is None:
                continue
            if isinstance(values, str):
                values = np.full(np.asarray(layout.arrays[name]).shape[1:], np.nan)
            field_arrays[name] = _vtu_value(np.asarray(values))
            if name in unit_of:
                units[name] = unit_of[name]
        if field_arrays:
            conventions["sets"] = {name: layout.set_of(name) for name in field_arrays}
    return point_data, cell_data, units, conventions, field_arrays


def _write_one(mesh, frame):
    from simcase import export
    point_data, cell_data, units, conventions, field_arrays = frame
    data = export.VtuData(mesh.points, mesh.vtu_cells(), point_data, cell_data,
                          {"units": units, "conventions": conventions, **field_arrays})
    with tempfile.TemporaryDirectory() as tmp:
        return export.write_vtu(data, Path(tmp) / "fields.vtu").read_bytes()


def _stable_zip(entries) -> bytes:
    """A ZIP of ``(name, bytes)`` in order, deflated, with a fixed time: the same entries give the same bytes."""
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as z:
        for name, data in entries:
            info = zipfile.ZipInfo(name, (1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            z.writestr(info, data)
    return buffer.getvalue()


def _pvd(entries) -> bytes:
    """A ParaView collection of ``(timestep, file)``, each timestep written with ``repr``."""
    lines = ['<?xml version="1.0" encoding="utf-8"?>',
             '<VTKFile type="Collection" version="0.1" byte_order="LittleEndian">', "  <Collection>"]
    lines += [f'    <DataSet timestep="{float(t)!r}" group="" part="0" file="{f}"/>' for t, f in entries]
    lines += ["  </Collection>", "</VTKFile>", ""]
    return "\n".join(lines).encode("utf-8")


def _stem(record, extension, k=None, table=None):
    doc = record.get("document") if isinstance(record.get("document"), dict) else {}
    name = doc.get("name") if isinstance(doc.get("name"), str) else ""
    parts = [name or "physics2d", str(record.get("run") or "run")]
    if table:
        parts.append(table)
    if k is not None:
        parts.append(str(k))
    return re.sub(r"[^A-Za-z0-9._-]", "_", "-".join(parts)) + "." + extension


def comps_of(layout, name):
    return layout.table[name][2]


def _estimate(layout, count, csv=False) -> int:
    """The export's size before writing: the mesh and each instant's values, 8 bytes a number (base64 adds a third)
    in a VTU; 25 characters a number in a CSV."""
    numbers = 0
    for name, (role, axis_kind, _) in layout.table.items():
        a = np.asarray(layout.arrays[name]) if not isinstance(layout.arrays, _Lazy) else None
        shape = a.shape if a is not None else tuple((layout.summary.get("field_shapes") or {}).get(name, ()))
        size = int(np.prod(shape)) if shape else 1
        if comps_of(layout, name) in COMPLEX:
            size *= 3
        if axis_kind in ("time", "time[1:]", "points", "frequency") and shape:
            size //= max(shape[0], 1)
            size *= count
        numbers += size
    numbers += 3 * layout.main.count
    return int(numbers * (25 if csv else 8 * 4 / 3))


def _check_bytes(layout, count, csv=False):
    size = _estimate(layout, count, csv)
    if size > EXPORT_BYTES:
        raise ExportRefused(409, f"the export would be about {_mb(size)} MB; export one instant, or from Python",
                            "bytes")


def _prepare(source, record):
    source = _open(source, record)
    try:
        table = table_of(record)
        check_table(table, list(source.arrays), source.summary)
        layout = _Layout(source, record, table)
        axis = _axis(source, record, layout.table)
    except BaseException:
        source.close()
        raise
    return source, layout, axis


def vtu(source, record, time_index=None):
    """``(file name, media type, bytes)``: the VTU of the record's instant ``time_index``, or for a run with instants
    and no ``time_index`` every instant of the result as a ZIP of ``fields_<k>.vtu`` and ``fields.pvd``; a
    conjugate run is a ZIP of ``heat.vtu`` and ``flow.vtu``. ``source`` is a result, a snapshot path or
    ``write_snapshot``'s answer. Raises ``ExportRefused``."""
    try:
        import meshio  # noqa: F401
    except ImportError:
        raise ExportRefused(409, MESHIO, "meshio") from None
    source, layout, axis = _prepare(source, record)
    try:
        j = _time_index(record, time_index, axis)
        last = None if axis is None else len(axis["values"]) - 1
        indices = list(range(len(axis["values"]))) if j == "all" else [j]
        _check_bytes(layout, len(indices))
        meshes = [("heat" if layout.flow is not None else "fields", layout.main, ("point", "cell", "region"))]
        if layout.flow is not None:
            meshes.append(("flow", layout.flow, ("flow_point", "flow_map")))
        if j != "all":
            entries = [(f"{label}.vtu", _write_one(mesh, _frame(layout, mesh, roles, j, last, axis, label)))
                       for label, mesh, roles in meshes]
            if len(entries) == 1:
                return _stem(record, "vtu", time_index if j is not None else None), "application/octet-stream", \
                    entries[0][1]
            return _stem(record, "zip", time_index if j is not None else None), "application/zip", _stable_zip(entries)
        entries, collection = [], []
        for k in indices:
            for label, mesh, roles in meshes:
                file = f"{label}_{k}.vtu"
                entries.append((file, _write_one(mesh, _frame(layout, mesh, roles, k, last, axis, label))))
                collection.append((axis["values"][k], file))
        entries.append(("fields.pvd", _pvd(collection)))
        return _stem(record, "zip"), "application/zip", _stable_zip(entries)
    finally:
        source.close()


# ----------------------------------------------------------------------------- CSV

def _header(name, unit):
    return f"{name} [{unit}]" if unit else name


def _cells(values):
    """The CSV text of a column: ``repr`` of each double (NaN, inf and -0.0 as ``nan``, ``inf``, ``-0.0``), the
    integers' digits, booleans as 1 and 0, None as an empty cell."""
    if values is None:
        return None
    values = np.asarray(values)
    if values.dtype == np.bool_:
        values = values.astype(np.int64)
    if values.dtype.kind == "f":
        return [repr(v) for v in values.astype(np.float64).tolist()]
    return [str(v) for v in values.tolist()]


def _csv_bytes(header, columns, rows) -> bytes:
    """RFC 4180 text with ``\\n`` line ends: ``columns`` a list of lists of cells (or None: every cell empty)."""
    buffer = io.StringIO()
    writer = csv_module.writer(buffer, lineterminator="\n")
    writer.writerow(header)
    filled = [c if c is not None else [""] * rows for c in columns]
    for c, column in zip(header, filled):
        if len(column) != rows:
            raise ValueError(f"column {c!r} has {len(column)} cells, the table {rows} rows")
    writer.writerows(zip(*filled))
    return buffer.getvalue().encode("utf-8")


def _columns_of(layout, name, values, rows, unit_of, pad=0):
    """(headers, columns) of one array in a CSV table: split into components when it has them; ``pad`` empty cells
    after its values (the midpoint rows of a vertex-only array)."""
    role, axis_kind, comps = layout.table[name]
    unit = unit_of.get(name)
    headers, columns = [], []
    if comps in COMPLEX:
        if values is None or isinstance(values, str):
            parts = _complex_parts(name, np.zeros((0, 2) if comps == "complex_vector" else 0, dtype=complex), comps,
                                   unit)
            parts = [(n, None, u, vec) for n, _, u, vec in parts]
        else:
            parts = _complex_parts(name, values, comps, unit)
        for out_name, v, u, vector in parts:
            for c, suffix in enumerate(layout.coordinates if vector else [None]):
                headers.append(_header(f"{out_name}_{suffix}" if suffix else out_name, u))
                columns.append(None if v is None else _cells(v[..., c] if suffix else v) + [""] * pad)
        return headers, columns
    suffixes = layout.components(name) if comps else [None]
    for c, suffix in enumerate(suffixes):
        headers.append(_header(_part(name, suffix) if suffix else name, unit))
        if values is None or isinstance(values, str):
            columns.append(None)
            continue
        v = (values[c] if comps == "rows" else values[..., c]) if suffix else values
        cells = _cells(v)
        columns.append(cells + [""] * pad)
    return headers, columns


def _nodes_csv(layout, j, last):
    mesh = layout.main
    unit_of = layout.units()
    flow = layout.flow
    # rows: the main mesh's vertices, then its edge midpoints when it or the fluid mesh holds a P2 array
    edges = mesh.edges
    with_midpoints = mesh.quadratic or (flow is not None and flow.quadratic and edges is not None)
    x = np.asarray(layout.arrays[layout.role_of["points"]], dtype=np.float64)
    if mesh.full:                       # the result's points hold the midpoints already: written as they are
        x = x[:mesh.n]
    n = len(x)
    rows = n + (len(edges) if with_midpoints else 0)
    coordinate_unit = unit_of.get(layout.role_of["points"], "m")
    xy = np.asarray(layout.arrays[layout.role_of["points"]], dtype=np.float64) if mesh.full else \
        x if not with_midpoints else np.concatenate([x, 0.5 * (x[edges[:, 0]] + x[edges[:, 1]])])
    header = ["node", *(_header(c, coordinate_unit) for c in layout.coordinates), "midpoint"]
    columns = [[str(i) for i in range(rows)], _cells(xy[:, 0]), _cells(xy[:, 1]),
               [""] * n + ([f"{a} {b}" for a, b in edges.tolist()] if with_midpoints else [])]
    for name, (role, axis_kind, _) in layout.table.items():
        if role not in ("point", "flow_point", "flow_map"):
            continue
        values = _instant(layout.arrays[name], axis_kind, j, last)
        if role == "point":
            count = (values.shape[-1] if layout.table[name][2] == "rows" else len(values)) \
                if isinstance(values, np.ndarray) else rows
            pad = rows - count
            h, c = _columns_of(layout, name, values, rows, unit_of, pad=pad)
        else:
            h, c = _columns_of(layout, name, None, rows, unit_of)
            if isinstance(values, np.ndarray):
                c = _flow_on_region(layout, name, values, rows, with_midpoints)
            if role == "flow_map":
                h = ["flow_node"]
        header += h
        columns += c
    return _csv_bytes(header, columns, rows)


def _flow_on_region(layout, name, values, rows, with_midpoints):
    """The fluid mesh's values at the region mesh's rows (its vertices and, for a P2 array, the midpoints of the
    region edges that are fluid edges); empty cells elsewhere. ``flow_map`` becomes the inverse: the fluid vertex at
    each region vertex."""
    role, _, comps = layout.table[name]
    node, n = layout.flow_node, len(layout.flow_inverse)
    if role == "flow_map":
        inverse = layout.flow_inverse
        return [[str(v) if v >= 0 else "" for v in inverse.tolist()] + [""] * (rows - n)]
    suffixes = layout.components(name) if comps else [None]
    fn = len(node)
    at = {}
    for r, f in zip(node.tolist(), range(fn)):
        at[r] = f
    if name in layout.p2 and with_midpoints:
        main_edges = layout.main.edges
        index = {(int(min(a, b)), int(max(a, b))): n + i for i, (a, b) in enumerate(main_edges.tolist())}
        for k, (a, b) in enumerate(layout.flow.edges.tolist()):
            ra, rb = int(node[a]), int(node[b])
            at[index[(min(ra, rb), max(ra, rb))]] = fn + k
    rows_of = np.array(sorted(at), dtype=np.int64)
    take = np.array([at[r] for r in rows_of.tolist()], dtype=np.int64)
    out = []
    for c, suffix in enumerate(suffixes):
        v = values[..., c] if suffix else values
        cells = [""] * rows
        for r, text in zip(rows_of.tolist(), _cells(v[take])):
            cells[r] = text
        out.append(cells)
    return out


def _triangles_csv(layout, j, last):
    mesh = layout.main
    unit_of = layout.units()
    x = np.asarray(layout.arrays[layout.role_of["points"]], dtype=np.float64)
    tris = mesh.tris
    T = len(tris)
    centroid = (x[tris[:, 0]] + x[tris[:, 1]] + x[tris[:, 2]]) / 3.0
    coordinate_unit = unit_of.get(layout.role_of["points"], "m")
    header, columns = ["triangle"], [[str(i) for i in range(T)]]
    if "region" in layout.role_of:
        header.append("region")
        columns.append(_cells(layout.arrays[layout.role_of["region"]]))
    header += [_header(f"centroid_{c}", coordinate_unit) for c in layout.coordinates]
    columns += [_cells(centroid[:, 0]), _cells(centroid[:, 1])]
    for name, (role, axis_kind, _) in layout.table.items():
        if role != "cell":
            continue
        values = _instant(layout.arrays[name], axis_kind, j, last)
        h, c = _columns_of(layout, name, values, T, unit_of)
        header += h
        columns += c
    return _csv_bytes(header, columns, T)


def _domain_csv(layout, axis, indices, last):
    unit_of = layout.units()
    names = [n for n, (role, _, _) in layout.table.items() if role == "domain"]
    if axis is None and not names:
        raise ExportRefused(400, "table: this run has no domain values; nodes or triangles.", "table", "/table")
    header, columns = [], []
    if axis is not None:
        header.append(_header(axis["name"], axis.get("unit")))
        values = np.asarray(axis["values"])[indices]
        columns.append(_cells(values.astype(np.int64) if axis.get("integer") else values))
    rows = len(indices) if axis is not None else 1
    for name in names:
        _, axis_kind, _ = layout.table[name]
        a = np.asarray(layout.arrays[name])
        per = []
        for j in (indices if axis is not None else [None]):
            per.append(_instant(a, axis_kind, j, last))
        width = len(layout.components(name)) if layout.table[name][2] else 0
        suffixes = layout.components(name) if width else [None]
        for c, suffix in enumerate(suffixes):
            header.append(_header(_part(name, suffix) if suffix else name, unit_of.get(name)))
            cells = []
            for v in per:
                if v is None or isinstance(v, str):
                    cells.append("")
                else:
                    cells += _cells(np.atleast_1d(v[..., c] if suffix else v))
            columns.append(cells)
    return _csv_bytes(header, columns, rows)


def _set_csv(layout, table, j, last):
    """One set's table: ``entry`` and each of its arrays (split into components when they have them)."""
    unit_of = layout.units()
    names = [n for n, (role, _, _) in layout.table.items() if role == "set" and layout.set_of(n) == table]
    rows = int(np.asarray(layout.arrays[names[0]]).shape[-1 if layout.table[names[0]][1] else 0]) if names else 0
    header, columns = ["entry"], [[str(i) for i in range(rows)]]
    for name in names:
        values = _instant(layout.arrays[name], layout.table[name][1], j, last)
        h, c = _columns_of(layout, name, values, rows, unit_of)
        header += h
        columns += c
    return _csv_bytes(header, columns, rows)


def csv(source, record, table, time_index=None):
    """``(file name, media type, bytes)``: the CSV ``table`` (``nodes``, ``triangles`` or ``domain``) at the record's
    instant ``time_index``; without one, for a run with instants, the nodes and triangles of every instant of the
    result as a ZIP of ``<table>_<k>.csv`` and the domain table with a row per instant. Raises ``ExportRefused``."""
    if table not in TABLES and table not in SET_LOCATIONS:
        raise ExportRefused(400, "table: nodes, triangles or domain.", "table", "/table")
    source, layout, axis = _prepare(source, record)
    try:
        if table in SET_LOCATIONS and table not in layout.sets():
            known = ", ".join(list(TABLES) + layout.sets())
            raise ExportRefused(400, f"table: {known}.", "table", "/table")
        j = _time_index(record, time_index, axis)
        last = None if axis is None else len(axis["values"]) - 1
        indices = list(range(len(axis["values"]))) if j == "all" else [j]
        _check_bytes(layout, len(indices), csv=True)
        media = "text/csv; charset=utf-8"
        if table == "domain":
            if j is None:
                return _stem(record, "csv", table=table), media, _domain_csv(layout, None, [None], last)
            return (_stem(record, "csv", None if j == "all" else time_index, table), media,
                    _domain_csv(layout, axis, indices, last))
        write = _nodes_csv if table == "nodes" else _triangles_csv if table == "triangles" else \
            (lambda lay, k, last_: _set_csv(lay, table, k, last_))
        if j != "all":
            return (_stem(record, "csv", time_index if j is not None else None, table), media,
                    write(layout, j, last))
        entries = [(f"{table}_{k}.csv", write(layout, k, last)) for k in indices]
        return _stem(record, "zip", table=table), "application/zip", _stable_zip(entries)
    finally:
        source.close()
