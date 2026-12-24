# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Field export of Studio's 2D physics page (``simcase.studio.physics2d_export``): the engine side.

Registered (2026-12-23, before implementation; thresholds fixed there):

- E1 identity: one shipped example of each type, one thread, at every instant and as all instants. Each VTU is read
  back by the independent reader (``cad_export_readers.read_vtu``: the standard library and numpy, no writer) and
  by meshio; every array equals ``simcase.run(doc).arrays()`` compared as uint64 (so NaN counts) and the points
  equal ``node_coordinates``; the CSV parsed with ``float()`` is equal too, NaN, inf and -0.0 to the same bits class.
- E2 completeness: the exported names are the ``arrays()`` names mapped by the adapter's table, each entry agrees
  with the summary's ``field_locations`` and ``field_time_axes``, and an unmapped array fails.
- E3 P2: type 22 cells iff the layout has a P2 array; each midpoint is 0.5 (a + b) of VTK's edge pair, exactly; on
  plane Poiseuille flow (exact in P2) VTK's quadratic shape functions at every centroid give the parabola within
  1e-10 U_max.
- E4 regions and boundaries: the lines are the record's ``mesh.boundary``, edge for edge per name; ``region`` is
  ``triangle_regions``; the -1 counts are the number of lines and of triangles.
- E5 instants: ``time_index`` k gives the axis value of record instant k exactly; the PVD timesteps are the
  result's axis, one per instant; a ``time[1:]`` array is NaN at 0 and ``a[k-1]`` at k; last-state arrays appear at
  the last instant only, static arrays at every instant.
- E6 storage: ``ARRAYS_BYTES`` = 1 KB gives ``size`` and no file; too little free disk gives ``size`` naming the free
  space and no file; one flipped byte gives ``digest`` and no bytes; the start-up cleanup removes only this prefix's
  directories whose process is gone. The seconds the snapshot adds are printed (no gate).
- E7 refusals in their words, code, reason and path; E8 the same run exported twice gives identical bytes.
"""
from __future__ import annotations

import base64
import functools
import io
import json
import os
import subprocess
import sys
import zipfile
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

import cad_export_readers as reader  # noqa: E402
from simcase import Document, run  # noqa: E402
from simcase.studio import physics2d_export as X  # noqa: E402
from simcase.studio import physics2d_runs  # noqa: E402

meshio = pytest.importorskip("meshio", reason="install the export extra: pip install 'simcase[export]'")

#: one shipped example per type; the Navier–Stokes cavity runs here at twice its element size (the shipped mesh
#: and the MOS capacitor are the slow tests)
CASES = {"flow.stokes2d": "flow_channel_post", "flow.stokes2d axisymmetric": "flow_pipe_axisymmetric",
         "flow.navier_stokes2d": "flow_lid_cavity coarse", "flow.darcy2d": "porous_sheet_pile_seepage",
         "flow.darcy_transient2d": "porous_drained_layer", "mechanics.poroelasticity2d": "porous_terzaghi_column",
         "thermal.conjugate2d": "conjugate_chip_channel", "semiconductor.steady2d": "semiconductor_pn_diode",
         "flow.transient_navier_stokes2d": "transient_channel_startup short",
         "species.transport2d": "species_tubular_reactor", "species.transport2d with flow": "species_channel_stokes_reactor",
         "species.transport2d in time": "studio:species:2", "mechanics.phase_field_fracture2d": "studio:fracture:0",
         "thermal.phase_change2d": "studio:phase-change:1",
         "electrochemistry.secondary2d": "electrochemistry_secondary_cell",
         "electrochemistry.tertiary2d": "electrochemistry_binary_layer",
         "electrochemistry.tertiary2d in time": "electrochemistry_porous_transient",
         "mechanics.contact2d": "contact_cylinder_on_block coarse", "mechanics.contact2d on a path": "studio:contact:1 coarse",
         "acoustics.thermoviscous2d": "studio:acoustics:2", "acoustics.thermoviscous2d moving frame": "bonded_film_absorber"}
POISEUILLE_BOUND = 1e-10


def example(name) -> dict:
    if name.startswith("studio:"):            # a 2D page's own shipped example: studio:<file>:<index>
        if name.endswith(" coarse"):          # at twice its element size
            doc = example(name.removesuffix(" coarse"))
            value, unit = doc["mesh"]["element_size"].split()
            doc["mesh"]["element_size"] = f"{2 * float(value):g} {unit}"
            return doc
        _, stem, index = name.split(":")
        static = ROOT / "packages" / "simcase" / "src" / "simcase" / "studio" / "static"
        return json.loads((static / f"physics2d-{stem}-examples.json").read_text(encoding="utf-8"))[int(index)]["document"]
    if name.endswith(" short"):               # the first ten steps of a run in time
        doc = example(name.removesuffix(" short"))
        doc["study"]["time"]["values"] = doc["study"]["time"]["values"][:11]
        return doc
    coarse = name.endswith(" coarse")
    doc = json.loads((ROOT / "examples" / "simcase" / f"{name.removesuffix(' coarse')}.json").read_text(encoding="utf-8"))
    if coarse and name.startswith("flow_lid_cavity"):
        doc["mesh"]["element_size"] = "0.0625 mm"
    elif coarse:                              # at twice its element size
        value, unit = doc["mesh"]["element_size"].split()
        doc["mesh"]["element_size"] = f"{2 * float(value):g} {unit}"
    return doc


def record_of(doc, result) -> dict:
    """The record the shell keeps: the adapter's record, ``result_sha256`` and the shell's keys."""
    a = physics2d_runs.adapter_for(doc)
    rec = a.record(result)
    rec["result_sha256"] = a.digests(result)
    return {"result": physics2d_runs.RECORD, "run": "p2d-0123456789ab", "adapter": a.ID,
            "kind": physics2d_runs.kind_of(doc), "document": doc, "seconds": 0.0, **rec}


@functools.cache
def solved(name):
    doc = example(name)
    result = run(Document.from_dict(doc))
    return result, record_of(doc, result)


def u64(a):
    a = np.ascontiguousarray(a, dtype=np.float64)
    return a.view(np.uint64)


def same(a, b) -> bool:
    """Bit equality of two arrays (float64 as uint64, so NaN counts; integers as they are)."""
    a, b = np.asarray(a), np.asarray(b)
    if a.shape != b.shape:
        return False
    if a.dtype.kind == "f" or b.dtype.kind == "f":
        return np.array_equal(u64(a), u64(b))
    return np.array_equal(a.astype(np.int64), b.astype(np.int64))


def members(blob) -> dict:
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        return {n: z.read(n) for n in z.namelist()}


def both(tmp_path, data, label="x"):
    """The VTU read by the independent reader and by meshio, with each reader's cell blocks as (type, nodes)."""
    ours = reader.read_vtu(data.decode("utf-8"))
    path = tmp_path / f"{label}.vtu"
    path.write_bytes(data)
    theirs = meshio.read(path)
    names = {"line": 3, "triangle": 5, "triangle6": 22}
    assert [(t, b.tolist()) for t, b in ours["blocks"]] == [(names[c.type], c.data.tolist()) for c in theirs.cells]
    return ours, theirs


def decode_u4(text):
    return np.frombuffer(base64.b64decode(text), dtype="<u4").astype(np.int64).reshape(-1, 2)


# ----------------------------------------------------------------------------- what each VTU must hold (the test's own)

def locations(summary):
    return summary["field_locations"]


def p2(summary, name):
    return locations(summary)[name].endswith("p2_nodes_then_edge_midpoints")


def part(name, suffix):
    """The exported name of one component (the export's _part)."""
    return suffix if str(suffix).startswith(name + "_") else f"{name}_{suffix}"


def level(magnitude):
    """The test's own level: dB re 20 µPa rms of an amplitude, NaN where it is 0."""
    with np.errstate(divide="ignore"):
        out = 20 * np.log10(np.asarray(magnitude, dtype=np.float64) / (np.sqrt(2.0) * 20e-6))
    out[~np.isfinite(out)] = np.nan
    return out


def parts(name, c, summary, array, record=None):
    """[(index, suffix, take)] of an entry's components: ``take(v)`` picks the component's values."""
    if c in ("complex", "complex_level", "complex_vector"):          # a complex array's parts (and its level)
        out = [(None, "re", lambda v: np.asarray(v).real), (None, "im", lambda v: np.asarray(v).imag)]
        return out + ([(None, "level", lambda v: level(np.abs(v)))] if c == "complex_level" else [])
    comps = (summary.get("field_components") or {}).get(name)
    if c == "rows":
        names = comps or [str(i) for i in range(np.asarray(array).shape[-2])]
        return [(k, s, lambda v, k=k: v[k]) for k, s in enumerate(names)]
    if c:
        names = comps or (record or {}).get("mesh", {}).get("coordinates") or ["x", "y"]
        return [(k, s, lambda v, k=k: v[..., k]) for k, s in enumerate(names)]
    return [(None, None, lambda v: v)]


def at(a, axis, j, last):
    """The test's reading of an entry's axis: the values at result index j, None (none at j), or "nan"."""
    if axis is None or j is None:
        return np.asarray(a)
    if axis == "last":
        return np.asarray(a) if j == last else None
    if axis == "time[1:]":
        return "nan" if j == 0 else np.asarray(a[j - 1])
    return np.asarray(a[j])


def expected_arrays(arrays, summary, table, j, last, roles, edges):
    """{exported name: (kind, values)}: kind "point" or "cell", the values as the result's arrays give them (the
    vertex rows only for a vertex-only array; midpoint values are checked apart)."""
    out = {}
    comps = summary.get("field_components") or {}
    for name, (role, axis, c) in table.items():
        if name not in arrays or role not in roles:
            continue
        v = at(arrays[name], axis, j, last)
        if v is None:
            continue
        if isinstance(v, str):
            v = np.full(np.asarray(arrays[name]).shape[1:], np.nan)
        kind = "cell" if role in ("cell", "region") else "point"
        if c in ("split", "rows", "complex", "complex_level", "complex_vector"):
            for _k, s, take in parts(name, c, summary, arrays[name]):
                out[part(name, s)] = (kind, take(v))
        elif role == "region":
            out["region"] = (kind, v)
        else:
            out[name] = (kind, v)
    return out


def check_frame(parsed, mesh_read, arrays, summary, table, j, last, record, flow=False):
    """One VTU against the result's arrays: points, cells, every array, the lines and their cell data."""
    ours, theirs = parsed, mesh_read
    x = np.asarray(arrays["node_coordinates"], dtype=np.float64)
    roles = ("flow_point", "flow_map") if flow else ("point", "cell", "region")
    if flow:
        node = np.asarray(arrays["flow_node_to_node"])
        x = x[node]
        tris, edges = arrays["flow_triangles"], arrays["flow_edges"]
        quadratic = any(p2(summary, n) for n, (r, _, _) in table.items() if r == "flow_point")
    else:
        tris, edges = arrays["triangles"], arrays.get("edges")
        quadratic = any(p2(summary, n) for n, (r, _, _) in table.items() if r == "point" and n in arrays)
    full = np.asarray(tris).shape[1] == 6           # a quadratic connectivity on all its points (flow in time)
    n, T = len(x), len(tris)
    pts = ours["points"]
    assert same(pts[:n, :2], x) and same(theirs.points[:n, :2], x)
    assert not pts[:, 2].any()
    blocks = ours["blocks"]
    assert blocks[0][0] == (22 if quadratic or full else 5)          # E3: type 22 iff a P2 array
    cells = blocks[0][1]
    if full:                                         # the result's connectivity as it is, VTK's order checked
        quadratic = True
        assert same(cells, tris) and len(pts) == n
        n = int(np.asarray(tris)[:, :3].max()) + 1
        tris = np.asarray(tris)[:, :3]
    assert same(cells[:, :3], tris)
    if quadratic:
        assert len(pts) == n + len(edges)
        for c, (i, k) in enumerate(((0, 1), (1, 2), (2, 0))):          # E3: VTK's order, exact midpoints
            assert same(pts[cells[:, 3 + c], :2], 0.5 * (pts[cells[:, i], :2] + pts[cells[:, k], :2]))
        assert same(pts[n:, :2], 0.5 * (x[edges[:, 0]] + x[edges[:, 1]]))
    lines = blocks[1][1] if len(blocks) > 1 else np.zeros((0, 2), dtype=np.int64)
    L = len(lines)
    exp = expected_arrays(arrays, summary, table, j, last, roles, edges)
    got_names = set(ours["point_data"]) | set(ours["cell_data"]) - {"boundary"}
    assert got_names == set(exp), (sorted(got_names), sorted(exp))       # E2: the names, no more, no fewer
    for name, (kind, v) in exp.items():
        if kind == "point":
            for got in (ours["point_data"][name], theirs.point_data[name]):
                vector = got.ndim == 2 and got.shape[1] == 3 and np.asarray(v).ndim == 2
                g = got[:, :2] if vector else got
                if vector:
                    assert not got[:, 2].any()
                rows = len(v)
                assert same(g[:rows], v), name                             # E1: bit for bit
                if quadratic and rows < len(pts):                          # a vertex-only array: the edge mean
                    e = edges
                    want = (0.5 * (v[e[:, 0]] + v[e[:, 1]]) if np.asarray(v).dtype.kind == "f"
                            else np.full(len(e), -1))
                    assert same(g[rows:], want), name
        else:
            got = ours["cell_data"][name]
            mine = np.concatenate(theirs.cell_data[name]) if name in theirs.cell_data else None
            for g in (got, mine):
                vector = g.ndim == 2 and g.shape[1] == 3 and np.asarray(v).ndim == 2
                g2 = g[:, :2] if vector else g
                assert same(g2[:T], v), name
                if L:
                    tail = g2[T:]
                    assert (tail == -1).all() if name == "region" else np.isnan(tail).all()
    if L and not flow:
        names = sorted(record["mesh"]["boundary"])
        boundary = ours["cell_data"]["boundary"]
        assert (boundary[:T] == -1).sum() == T and (boundary[T:] >= 0).all()         # E4
        for i, name in enumerate(names):                                              # E4: edge for edge per name
            assert same(lines[boundary[T:] == i], decode_u4(record["mesh"]["boundary"][name])), name
        assert len(lines) == sum(len(decode_u4(t)) for t in record["mesh"]["boundary"].values())
        if "region" in exp:
            region = ours["cell_data"]["region"]
            assert (region == -1).sum() == L
    return ours


def csv_rows(data):
    header, rows = reader.read_csv(data)
    return header, rows


def check_csv_column(header, rows, title, values):
    """A CSV column parsed with float() equals the values, NaN, inf and -0.0 included (bits class: NaN is NaN)."""
    i = header.index(title)
    cells = [r[i] for r in rows]
    v = np.asarray(values)
    assert len(cells) >= len(v)
    parsed = np.array([float(c) for c in cells[:len(v)]])
    if v.dtype.kind == "f":
        nan = np.isnan(v)
        assert (np.isnan(parsed) == nan).all(), title
        assert np.array_equal(u64(parsed[~nan]), u64(v[~nan])), title
    else:
        assert np.array_equal(parsed, v.astype(np.float64)), title
    return cells[len(v):]


def unit_title(name, unit):
    return f"{name} [{unit}]" if unit else name


def check_csv_nodes(data, arrays, summary, table, j, last, record):
    header, rows = csv_rows(data)
    units = summary["field_units"]
    coords = record["mesh"]["coordinates"]
    x = np.asarray(arrays["node_coordinates"])
    check_csv_column(header, rows, f"{coords[0]} [m]", x[:, 0])
    check_csv_column(header, rows, f"{coords[1]} [m]", x[:, 1])
    comps = summary.get("field_components") or {}
    for name, (role, axis, c) in table.items():
        if role != "point" or name not in arrays:
            continue
        v = at(arrays[name], axis, j, last)
        for k, s, take in parts(name, c, summary, arrays[name], record):
            unit = "dB" if s == "level" and c == "complex_level" else units.get(name)
            if c == "complex_vector":                                       # each part's coordinates
                for i, axis_name in enumerate(record["mesh"].get("coordinates") or ["x", "y"]):
                    title = unit_title(f"{part(name, s)}_{axis_name}", unit)
                    if v is None or isinstance(v, str):
                        assert all(r[header.index(title)] == "" for r in rows), title
                    else:
                        check_csv_column(header, rows, title, take(v)[..., i])
                continue
            title = unit_title(part(name, s) if s else name, unit)
            if v is None or isinstance(v, str):
                assert all(r[header.index(title)] == "" for r in rows), title
                continue
            rest = check_csv_column(header, rows, title, take(v))
            assert all(cell == "" for cell in rest), title                  # vertex-only: no value at midpoints
    return header, rows


def check_sets(field_data, arrays, summary, table, j, last):
    """The set arrays of one VTU: FieldData arrays, bit for bit, and their CSV tables (``entry`` and each array)."""
    for name, (role, axis, c) in table.items():
        if role != "set" or name not in arrays:
            continue
        v = at(arrays[name], axis, j, last)
        if v is None:
            assert name not in field_data, name
            continue
        assert same(np.asarray(field_data[name]).reshape(np.shape(v)), v), name


def check_csv_sets(result, record, arrays, summary, table, j, last, k=None):
    units = summary["field_units"]
    for set_name in dict.fromkeys(X._family(summary["field_locations"][n])[1] for n, (r, _, _) in table.items()
                                  if r == "set" and n in arrays):
        header, rows = csv_rows(X.csv(result, record, set_name, k)[2])
        assert header[0] == "entry"
        for name, (role, axis, c) in table.items():
            if role != "set" or name not in arrays or X._family(summary["field_locations"][name])[1] != set_name:
                continue
            check_csv_column(header, rows, unit_title(name, units.get(name)), at(arrays[name], axis, j, last))


def check_csv_triangles(data, arrays, summary, table, j, last):
    header, rows = csv_rows(data)
    units = summary["field_units"]
    comps = summary.get("field_components") or {}
    if "triangle_regions" in arrays:
        check_csv_column(header, rows, "region", arrays["triangle_regions"])
    for name, (role, axis, c) in table.items():
        if role != "cell" or name not in arrays:
            continue
        v = at(arrays[name], axis, j, last)
        for k, s, take in parts(name, c, summary, arrays[name]):
            title = unit_title(part(name, s) if s else name, units.get(name))
            if v is None or isinstance(v, str):
                assert all(r[header.index(title)] == "" for r in rows), title
                continue
            check_csv_column(header, rows, title, take(v))


# ----------------------------------------------------------------------------- E1, E2, E3, E4, E5 on the shipped examples

def _export_all(result, record):
    instants = X.record_instants(record)
    if instants is None:
        return None, X.vtu(result, record)
    return instants, X.vtu(result, record, None)


@pytest.mark.parametrize("name", [pytest.param(n, id=k) for k, n in CASES.items()]
                         + [pytest.param("flow_lid_cavity", id="flow.navier_stokes2d shipped", marks=pytest.mark.slow)])
def test_e1_to_e5_every_instant_of_a_shipped_example_is_its_arrays_bit_for_bit(name, tmp_path):
    result, record = solved(name)
    arrays, summary = X.arrays_of(result), result.summary()
    table = X.table_of(record)
    X.check_table(table, list(arrays), summary)                        # E2: every array mapped, entries agree
    instants, (name, media, blob) = _export_all(result, record)
    conjugate = "flow_triangles" in arrays
    if instants is None:
        if conjugate:
            assert media == "application/zip" and name.endswith(".zip")
            files = members(blob)
            assert list(files) == ["heat.vtu", "flow.vtu"]
            for label, flow in (("heat", False), ("flow", True)):
                ours, theirs = both(tmp_path, files[f"{label}.vtu"], label)
                check_frame(ours, theirs, arrays, summary, table, None, None, record, flow=flow)
        else:
            assert media == "application/octet-stream" and name.endswith(".vtu")
            ours, theirs = both(tmp_path, blob)
            check_frame(ours, theirs, arrays, summary, table, None, None, record)
            check_sets(ours["field_data"], arrays, summary, table, None, None)
            check_csv_sets(result, record, arrays, summary, table, None, None)
        nodes = X.csv(result, record, "nodes")[2]
        check_csv_nodes(nodes, arrays, summary, table, None, None, record)
        check_csv_triangles(X.csv(result, record, "triangles")[2], arrays, summary, table, None, None)
        if conjugate:                                                   # the fluid's values at the region rows
            header, rows = csv_rows(nodes)
            node = arrays["flow_node_to_node"]
            col = header.index("pressure [Pa]")
            got = np.array([float(rows[r][col]) for r in node.tolist()])
            assert same(got, arrays["pressure"])
            flow_node = header.index("flow_node")
            assert [int(rows[r][flow_node]) for r in node.tolist()] == list(range(len(node)))
        return
    axis = X._axis(X._open(result, record), record, table)
    count = len(axis["values"])
    last = count - 1
    files = members(blob)
    assert list(files) == [f"fields_{k}.vtu" for k in range(count)] + ["fields.pvd"]
    # E5: the PVD's timesteps are the result's axis, one per instant
    pvd = reader.read_pvd(files["fields.pvd"].decode("utf-8"))
    assert [f for _, f in pvd] == [f"fields_{k}.vtu" for k in range(count)]
    assert same([t for t, _ in pvd], axis["values"])
    if "time" in arrays:
        assert same(axis["values"], arrays["time"])
    nodes_zip = members(X.csv(result, record, "nodes")[2])
    triangles_zip = members(X.csv(result, record, "triangles")[2])
    assert list(nodes_zip) == [f"nodes_{k}.csv" for k in range(count)]
    for k in range(count):
        ours, theirs = both(tmp_path, files[f"fields_{k}.vtu"], f"f{k}")
        check_frame(ours, theirs, arrays, summary, table, k, last, record)
        check_sets(ours["field_data"], arrays, summary, table, k, last)
        check_csv_nodes(nodes_zip[f"nodes_{k}.csv"], arrays, summary, table, k, last, record)
        check_csv_triangles(triangles_zip[f"triangles_{k}.csv"], arrays, summary, table, k, last)
    # E5: time_index k is record instant k, the same bytes as the series' member, with its exact axis value
    for k, value in enumerate(instants):
        j = X.result_index(record, k, axis)
        one = X.vtu(result, record, k)[2]
        assert one == files[f"fields_{j}.vtu"]
        field = reader.read_vtu(one.decode("utf-8"))["field_data"]
        conventions = json.loads(bytes(field["conventions"].astype(np.uint8)).decode("utf-8"))
        if "time" in record:
            assert conventions["instant"]["value"] == value == arrays["time"][j]
        elif "frequency" in record:                  # an acoustic run: the frequency itself, exactly
            assert conventions["instant"]["value"] == value == arrays["frequency"][j]
            assert conventions["time_convention"] == summary["time_convention"]
        else:                                        # a sweep's point index, or a load path's step counted from 1
            assert conventions["instant"]["index"] == j and value == j + (1 if "path" in record else 0)
        assert X.csv(result, record, "nodes", k)[2] == nodes_zip[f"nodes_{j}.csv"]
        check_csv_sets(result, record, arrays, summary, table, j, last, k)
    domain = csv_rows(X.csv(result, record, "domain")[2])
    check_csv_column(*domain, unit_title(axis["name"], axis.get("unit")), axis["values"])


def test_e1_the_units_fielddata_are_the_registry_names_bare():
    result, record = solved(CASES["mechanics.poroelasticity2d"])
    data = X.vtu(result, record, 3)[2]
    field = reader.read_vtu(data.decode("utf-8"))["field_data"]
    units = json.loads(bytes(field["units"].astype(np.uint8)).decode("utf-8"))
    assert units == {"pore_pressure": "Pa", "darcy_velocity": "m/s", "displacement": "m",
                     "effective_stress_xx": "Pa", "effective_stress_yy": "Pa", "effective_stress_xy": "Pa",
                     "total_stress_xx": "Pa", "total_stress_yy": "Pa", "total_stress_xy": "Pa",
                     "volumetric_strain": "1", "fluid_content": "1"}
    conventions = json.loads(bytes(field["conventions"].astype(np.uint8)).decode("utf-8"))
    assert conventions["vertex_mean"] == {"pore_pressure": X.VERTEX_MEAN}
    assert conventions["boundary_names"] == sorted(record["mesh"]["boundary"])


def test_e1_axisymmetric_points_are_r_z_and_the_csv_says_so():
    result, record = solved(CASES["flow.stokes2d axisymmetric"])
    header = csv_rows(X.csv(result, record, "nodes")[2])[0]
    assert header[:4] == ["node", "r [m]", "z [m]", "midpoint"] and "velocity_r [m/s]" in header
    field = reader.read_vtu(X.vtu(result, record)[2].decode("utf-8"))["field_data"]
    conventions = json.loads(bytes(field["conventions"].astype(np.uint8)).decode("utf-8"))
    assert conventions["coordinates"] == ["r", "z"] and conventions["axisymmetric"] is True


# ----------------------------------------------------------------------------- E1: NaN, inf and -0.0

class Shifted:
    """A result whose arrays are another's with some values replaced (the record's digests follow them)."""

    def __init__(self, base, changes, summary=None):
        self.base, self.changes = base, changes
        self.field_layout = base.field_layout
        self._summary = summary

    def arrays(self):
        out = dict(self.base.arrays())
        out.update(self.changes)
        return out

    def summary(self):
        return self._summary if self._summary is not None else self.base.summary()


def test_e3_a_whole_quadratic_connectivity_is_used_as_given_only_in_vtks_order():
    """Flow in time gives its (T, 6) connectivity on points that hold the edge midpoints: the export writes it as it
    is, after checking that its midpoint columns are VTK's (0, 1), (1, 2), (2, 0) and its points the vertices and
    then the edges' midpoints; a connectivity in another order, or a moved midpoint, is not exported."""
    result, record = solved("transient_channel_startup short")
    a = result.arrays()
    swapped = a["triangles"].copy()
    swapped[:, [3, 5]] = swapped[:, [5, 3]]                     # the midpoints of (2, 0) and (0, 1) exchanged
    moved = a["node_coordinates"].copy()
    nv = int(a["triangles"][:, :3].max()) + 1
    moved[nv + 3] += 1e-6
    for change, words in (({"triangles": swapped}, "VTK's order"), ({"node_coordinates": moved}, "the edges' midpoints")):
        fake = Shifted(result, change)
        rec = dict(record, result_sha256={k: X.digest(v) for k, v in sorted(fake.arrays().items())})
        with pytest.raises(ValueError, match=words):
            X.vtu(fake, rec, 0)


def test_e1_nan_inf_and_negative_zero_come_back_from_the_vtu_and_the_csv(tmp_path):
    result, record = solved("flow_channel_post")
    a = result.arrays()
    pressure = a["pressure"].copy()
    pressure[:4] = [np.nan, np.inf, -np.inf, -0.0]
    velocity = a["velocity"].copy()
    velocity[0] = [-0.0, np.nan]
    velocity[-1] = [np.inf, 5e-324]
    fake = Shifted(result, {"pressure": pressure, "velocity": velocity})
    rec = dict(record, result_sha256={k: X.digest(v) for k, v in sorted(fake.arrays().items())})
    ours, theirs = both(tmp_path, X.vtu(fake, rec)[2])
    for got in (ours["point_data"]["pressure"], theirs.point_data["pressure"]):
        assert np.array_equal(u64(got[:len(pressure)]), u64(pressure))           # NaN bits too, from the VTU
    header, rows = csv_rows(X.csv(fake, rec, "nodes")[2])
    i = header.index("pressure [Pa]")
    assert [rows[k][i] for k in range(4)] == ["nan", "inf", "-inf", "-0.0"]
    check_csv_column(header, rows, "pressure [Pa]", pressure)
    check_csv_column(header, rows, "velocity_x [m/s]", velocity[:, 0])
    check_csv_column(header, rows, "velocity_y [m/s]", velocity[:, 1])
    assert np.signbit(float(rows[0][header.index("velocity_x [m/s]")]))


# ----------------------------------------------------------------------------- E2

def test_e2_an_unmapped_array_or_a_wrong_entry_fails(monkeypatch):
    from simcase.studio import physics2d_porous
    result, record = solved(CASES["mechanics.poroelasticity2d"])
    summary = result.summary()
    table = dict(physics2d_porous.EXPORT[record["kind"]])
    del table["volumetric_strain"]
    with pytest.raises(ValueError, match="does not map the arrays volumetric_strain"):
        X.check_table(table, list(result.arrays()), summary)
    monkeypatch.setitem(physics2d_porous.EXPORT, record["kind"], table)
    with pytest.raises(ValueError, match="volumetric_strain"):
        X.vtu(result, record, 0)
    wrong = dict(table, volumetric_strain=("cell", None, None))
    with pytest.raises(ValueError, match="volumetric_strain: axis None"):
        X.check_table(wrong, list(result.arrays()), summary)
    wrong["volumetric_strain"] = ("point", "time", None)
    with pytest.raises(ValueError, match="role point does not fit"):
        X.check_table(wrong, list(result.arrays()), summary)
    wrong["volumetric_strain"] = ("cell", "time", "vector")
    with pytest.raises(ValueError, match="without components"):
        X.check_table(wrong, list(result.arrays()), summary)


# ----------------------------------------------------------------------------- E3: plane Poiseuille in P2

def test_e3_vtk_quadratic_shape_functions_give_the_poiseuille_parabola(tmp_path):
    import studio_physics2d_cases as cases
    result = cases.poiseuille_result()
    record = record_of(cases.poiseuille_doc(), result)
    ours, theirs = both(tmp_path, X.vtu(result, record)[2])
    pts = ours["points"]
    cells = ours["blocks"][0][1]
    assert ours["blocks"][0][0] == 22
    u = ours["point_data"]["velocity"]
    # at the centroid (λ = 1/3 each): vertex functions λ(2λ − 1) = −1/9, edge functions 4 λi λj = 4/9
    weights = np.array([-1 / 9] * 3 + [4 / 9] * 3)
    ux = (u[cells, 0] * weights).sum(axis=1)
    uy = (u[cells, 1] * weights).sum(axis=1)
    y = pts[cells[:, :3], 1].mean(axis=1)
    exact = cases.poiseuille_velocity(y)
    umax = cases.POISEUILLE_G * cases.POISEUILLE_H ** 2 / (8 * cases.POISEUILLE_MU)
    err = max(np.abs(ux - exact).max(), np.abs(uy).max()) / umax
    print(f"E3 Poiseuille: largest centroid error {err:.3g} U_max over {len(cells)} triangles")
    assert err <= POISEUILLE_BOUND


# ----------------------------------------------------------------------------- E5: time[1:] and last-state arrays

def _lagged(monkeypatch):
    """The drained layer with two arrays added: ``lagged`` (time[1:] at the nodes) and ``final_flux`` (the last
    state, per triangle), entered in the table and the summary as an adapter would."""
    from simcase.studio import physics2d_porous
    result, record = solved(CASES["flow.darcy_transient2d"])
    a = result.arrays()
    T, n = a["pore_pressure"].shape
    lagged = np.arange((T - 1) * n, dtype=np.float64).reshape(T - 1, n) * 0.5
    final = np.linspace(-1, 1, len(a["triangles"]))
    summary = result.summary()
    summary = dict(summary, field_locations=dict(summary["field_locations"], lagged="times_nodes",
                                                  final_flux="triangles"),
                   field_time_axes=dict(summary["field_time_axes"], lagged="time[1:]"),
                   field_units=dict(summary["field_units"], lagged="Pa", final_flux="m/s"))
    fake = Shifted(result, {"lagged": lagged, "final_flux": final}, summary)
    rec = dict(record, result_sha256={k: X.digest(v) for k, v in sorted(fake.arrays().items())})
    table = dict(physics2d_porous.EXPORT[physics2d_porous.TRANSIENT], lagged=("point", "time[1:]", None),
                 final_flux=("cell", "last", None))
    monkeypatch.setitem(physics2d_porous.EXPORT, physics2d_porous.TRANSIENT, table)
    return fake, rec, lagged, final


def test_e5_a_time_lagged_array_is_nan_first_and_a_last_state_array_only_last(monkeypatch):
    fake, rec, lagged, final = _lagged(monkeypatch)
    files = members(X.vtu(fake, rec)[2])
    T = len(fake.arrays()["time"])
    for k in (0, 1, 2, T - 2, T - 1):
        got = reader.read_vtu(files[f"fields_{k}.vtu"].decode("utf-8"))
        if k == 0:
            assert np.isnan(got["point_data"]["lagged"]).all()
        else:
            assert same(got["point_data"]["lagged"], lagged[k - 1])
        assert ("final_flux" in got["cell_data"]) == (k == T - 1)
        if k == T - 1:
            cells = got["cell_data"]["final_flux"]
            assert same(cells[:len(final)], final) and np.isnan(cells[len(final):]).all()
        assert "pore_pressure" in got["point_data"]
    nodes = members(X.csv(fake, rec, "nodes")[2])
    h, rows = csv_rows(nodes["nodes_0.csv"])
    assert all(r[h.index("lagged [Pa]")] == "" for r in rows)
    h, rows = csv_rows(nodes["nodes_1.csv"])
    check_csv_column(h, rows, "lagged [Pa]", lagged[0])
    tri = members(X.csv(fake, rec, "triangles")[2])
    h, rows = csv_rows(tri["triangles_0.csv"])
    assert all(r[h.index("final_flux [m/s]")] == "" for r in rows)
    h, rows = csv_rows(tri[f"triangles_{T - 1}.csv"])
    check_csv_column(h, rows, "final_flux [m/s]", final)


def test_e5_the_semiconductor_instant_carries_its_voltages():
    result, record = solved(CASES["semiconductor.steady2d"])
    k = len(record["sweep"]["points"]) - 1
    field = reader.read_vtu(X.vtu(result, record, k)[2].decode("utf-8"))["field_data"]
    conventions = json.loads(bytes(field["conventions"].astype(np.uint8)).decode("utf-8"))
    point = record["sweep"]["points"][k]
    assert conventions["instant"]["index"] == point["index"]
    assert conventions["instant"]["voltages"] == point["voltages"]


# ----------------------------------------------------------------------------- E6: storage

def test_e6_a_snapshot_exports_the_same_bytes_and_reports_its_seconds(tmp_path):
    largest = max(CASES.values(), key=lambda n: sum(v.nbytes for v in X.arrays_of(solved(n)[0]).values()))
    result, record = solved(largest)
    directory = X.make_directory(tmp_path)
    assert directory.name.startswith(f"{X.PREFIX}{os.getpid()}-") and (directory.stat().st_mode & 0o777) == 0o700
    snap = X.write_snapshot(result, directory / "run.npz")
    size = sum(v.nbytes for v in X.arrays_of(result).values())
    print(f"E6 snapshot of {largest}: {size / 1e6:.2f} MB of arrays, file {snap['bytes'] / 1e6:.2f} MB, "
          f"{snap['seconds']:.3f} s")
    assert sorted(p.name for p in directory.iterdir()) == ["run.npz"]
    with np.load(snap["path"], allow_pickle=False) as archive:
        assert str(archive["field_layout"]) == result.field_layout
        assert json.loads(str(archive["metadata_json"]))["field_layout"] == result.field_layout
        for key, value in X.arrays_of(result).items():
            assert archive[key].dtype == value.dtype and archive[key].tobytes() == value.tobytes()
    k = 3 if X.record_instants(record) else None
    assert X.vtu(snap, record) == X.vtu(result, record)
    for source in (snap["path"], Path(snap["path"])):
        assert X.vtu(source, record, k) == X.vtu(result, record, k)
    assert X.csv(snap, record, "nodes", k) == X.csv(result, record, "nodes", k)
    X.remove_snapshot(snap["path"])
    assert not list(directory.iterdir())


def test_e6_over_the_cap_or_the_free_disk_no_file_is_kept(tmp_path, monkeypatch):
    result, record = solved("flow_channel_post")
    size = sum(v.nbytes for v in X.arrays_of(result).values())
    monkeypatch.setattr(X, "ARRAYS_BYTES", 1000)
    answer = X.write_snapshot(result, tmp_path / "run.npz")
    assert answer == {"refused": {"detail": f"This run's full arrays ({size / 1e6:.3g} MB) are over the 0.001 MB Studio "
                                            "keeps; export them from Python: simcase.run(document).arrays()",
                                  "code": "E-EXPORT", "reason": "size"}}
    assert not list(tmp_path.iterdir())
    with pytest.raises(X.ExportRefused) as refused:
        X.vtu(answer, record)
    assert refused.value.body() == answer["refused"] and refused.value.status == 409
    monkeypatch.setattr(X, "ARRAYS_BYTES", 256_000_000)
    import shutil
    free = int(1.5 * size)
    monkeypatch.setattr(shutil, "disk_usage", lambda path: shutil._ntuple_diskusage(10 * size, 10 * size - free, free))
    answer = X.write_snapshot(result, tmp_path / "run.npz")
    assert answer["refused"]["reason"] == "size" and answer["refused"]["code"] == "E-EXPORT"
    assert f"has {free / 1e6:.3g} MB free" in answer["refused"]["detail"]
    assert "need 2 times their size free" in answer["refused"]["detail"]
    assert not list(tmp_path.iterdir())
    free = 2 * size + 4096
    answer = X.write_snapshot(result, tmp_path / "run.npz")
    assert "path" in answer and sorted(p.name for p in tmp_path.iterdir()) == ["run.npz"]


def _flipped(path, out, name):
    """The snapshot with one byte of one array flipped, written again as a valid npz (its CRC right)."""
    with np.load(path, allow_pickle=False) as archive:
        arrays = {k: archive[k] for k in archive.files}
    raw = bytearray(arrays[name].tobytes())
    raw[len(raw) // 2] ^= 0x01
    arrays[name] = np.frombuffer(bytes(raw), dtype=arrays[name].dtype).reshape(arrays[name].shape)
    with open(out, "wb") as stream:
        np.savez(stream, **arrays)
    return out


def test_e6_one_flipped_byte_is_refused_as_digest_and_serves_nothing(tmp_path):
    result, record = solved("porous_terzaghi_column")
    snap = X.write_snapshot(result, tmp_path / "run.npz")
    for name in ("displacement", "time", "triangles"):
        bad = _flipped(snap["path"], tmp_path / f"bad-{name}.npz", name)
        for call in (lambda: X.vtu(bad, record, 0), lambda: X.vtu(bad, record), lambda: X.csv(bad, record, "nodes")):
            with pytest.raises(X.ExportRefused) as refused:
                call()
            assert refused.value.body() == {"detail": X.DIGEST, "code": "E-EXPORT", "reason": "digest"}
    raw = bytearray(Path(snap["path"]).read_bytes())          # a byte flipped in the file itself (its CRC wrong)
    raw[len(raw) // 2] ^= 0xFF
    (tmp_path / "raw.npz").write_bytes(bytes(raw))
    with pytest.raises(X.ExportRefused, match="do not match"):
        X.vtu(tmp_path / "raw.npz", record, 0)
    with pytest.raises(X.ExportRefused, match="do not match"):        # a result that is not the record's
        X.vtu(solved("flow_channel_post")[0], record, 0)


def test_e6_start_up_removes_only_this_prefixs_directories_whose_process_is_gone(tmp_path):
    done = subprocess.run([sys.executable, "-c", "import os; print(os.getpid())"], capture_output=True, text=True)
    dead = int(done.stdout)
    for name in (f"{X.PREFIX}{dead}-abc123", f"{X.PREFIX}{os.getpid()}-mine", f"openphysics-p3d-{dead}-abc",
                 f"{X.PREFIX}{dead}"):
        (tmp_path / name).mkdir()
        (tmp_path / name / "run.npz").write_bytes(b"x")
    (tmp_path / f"{X.PREFIX}{dead}-file").write_bytes(b"x")
    (tmp_path / "target").mkdir()
    (tmp_path / f"{X.PREFIX}{dead}-link").symlink_to(tmp_path / "target")
    live = X.make_directory(tmp_path)
    removed = X.remove_stale_directories(tmp_path)
    assert removed == [tmp_path / f"{X.PREFIX}{dead}-abc123"]
    assert sorted(p.name for p in tmp_path.iterdir()) == sorted(
        [f"{X.PREFIX}{os.getpid()}-mine", f"openphysics-p3d-{dead}-abc", f"{X.PREFIX}{dead}", f"{X.PREFIX}{dead}-file",
         "target", f"{X.PREFIX}{dead}-link", live.name])
    assert (tmp_path / "target").is_dir()


# ----------------------------------------------------------------------------- E7: refusals

def _refused(call):
    with pytest.raises(X.ExportRefused) as refused:
        call()
    return refused.value.status, refused.value.body()


def test_e7_the_refusals_in_their_words_code_reason_and_path(monkeypatch):
    result, record = solved("porous_terzaghi_column")
    n = len(record["time"]["values"])
    for bad in (True, "3", 3.0, n, -1, -2):
        assert _refused(lambda: X.vtu(result, record, bad)) == (400, {
            "detail": f"time_index: an integer from 0 to {n - 1} for this run, got {bad!r}", "code": "E-EXPORT",
            "reason": "time_index", "path": "/time_index"})
        assert _refused(lambda: X.csv(result, record, "nodes", bad))[1]["reason"] == "time_index"
    steady, steady_record = solved("flow_channel_post")
    assert X.vtu(steady, steady_record, -1) == X.vtu(steady, steady_record)
    assert _refused(lambda: X.vtu(steady, steady_record, 0)) == (400, {
        "detail": "time_index: -1 or nothing for this run, which has no instants, got 0", "code": "E-EXPORT",
        "reason": "time_index", "path": "/time_index"})
    assert _refused(lambda: X.csv(result, record, "boundary")) == (400, {
        "detail": "table: nodes, triangles or domain.", "code": "E-EXPORT", "reason": "table", "path": "/table"})
    assert _refused(lambda: X.csv(steady, steady_record, "domain")) == (400, {
        "detail": "table: this run has no domain values; nodes or triangles.", "code": "E-EXPORT", "reason": "table",
        "path": "/table"})
    monkeypatch.setattr(X, "EXPORT_BYTES", 10_000)
    status, body = _refused(lambda: X.vtu(result, record))
    assert status == 409 and body["reason"] == "bytes" and body["code"] == "E-EXPORT"
    assert body["detail"].startswith("the export would be about ") and body["detail"].endswith(
        " MB; export one instant, or from Python")
    assert _refused(lambda: X.csv(result, record, "nodes"))[1]["reason"] == "bytes"
    monkeypatch.setattr(X, "EXPORT_BYTES", 512_000_000)
    missing = dict(record)
    del missing["result_sha256"]
    assert _refused(lambda: X.vtu(result, missing, 0)) == (409, {"detail": X.DIGEST, "code": "E-EXPORT",
                                                                  "reason": "digest"})
    monkeypatch.setitem(sys.modules, "meshio", None)
    assert _refused(lambda: X.vtu(result, record, 0)) == (409, {
        "detail": "Install simcase[export] (meshio) to export results as VTU.", "code": "E-EXPORT", "reason": "meshio"})
    assert X.csv(result, record, "nodes", 0)[1] == "text/csv; charset=utf-8"     # the CSV needs no meshio


# ----------------------------------------------------------------------------- E8: bytes

def test_e8_the_same_run_exported_twice_gives_identical_bytes():
    import studio_physics2d_cases as cases
    doc = cases.couette()
    first = run(Document.from_dict(doc))
    second = run(Document.from_dict(doc))
    one, two = record_of(doc, first), record_of(doc, second)
    assert one["result_sha256"] == two["result_sha256"]
    assert X.vtu(first, one) == X.vtu(second, two) == X.vtu(first, one)
    for table in ("nodes", "triangles"):
        assert X.csv(first, one, table) == X.csv(second, two, table)
    result, record = solved(CASES["semiconductor.steady2d"])
    assert X.vtu(result, record) == X.vtu(result, record)
    assert X.csv(result, record, "nodes") == X.csv(result, record, "nodes")
    result, record = solved(CASES["flow.darcy_transient2d"])
    name, media, _ = X.vtu(result, record, 2)
    assert (name, media) == ("Drained_layer_with_a_falling_top_pressure-p2d-0123456789ab-2.vtu",
                             "application/octet-stream")


# ----------------------------------------------------------------------------- the slow one: the MOS capacitor

@pytest.mark.slow
def test_e1_the_shipped_mos_capacitor_every_bias_point(tmp_path):
    result, record = solved("semiconductor_mos_capacitor")
    arrays, summary = result.arrays(), result.summary()
    table = X.table_of(record)
    files = members(X.vtu(result, record)[2])
    count = int(summary["points"])
    for k in range(count):
        ours, theirs = both(tmp_path, files[f"fields_{k}.vtu"], f"m{k}")
        check_frame(ours, theirs, arrays, summary, table, k, count - 1, record)
    nodes = members(X.csv(result, record, "nodes")[2])
    check_csv_nodes(nodes[f"nodes_{count - 1}.csv"], arrays, summary, table, count - 1, count - 1, record)
