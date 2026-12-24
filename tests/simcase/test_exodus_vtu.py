# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Exodus II meshes (simcase.mesh_formats) and VTU read (simcase.export.read_vtu, write_vtu).

The independent references are stored readings: VTK 9.5.2 (vtkExodusIIReader, vtkXMLUnstructuredGridReader)
and meshio 5.3.5 with netCDF4 1.7.2, run once by a study on the files written here and on the fixtures in
tests/simcase/data/exodus and data/vtu (readings.json, readings_ours.json). Those libraries are not imported
here. meshio, the simcase[export] extra, is also read live for the VTU exports and for the VTU fixtures
without an AppendedData section (MESHIO_LIVE_FIXTURES).
"""

import copy
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest
from scipy.io import netcdf_file

from exodus_cases import case
from meshine import TetMesh, check
from simcase import Document, export, run
from simcase.examples import EXAMPLES as BUILT_IN
from simcase.mesh_formats import read_exodus, read_exodus_variables, write_exodus

ROOT = Path(__file__).resolve().parents[2]
DATA = Path(__file__).parent / "data"
EXODUS = DATA / "exodus"
VTU = DATA / "vtu"
VTU_FIXTURES = sorted(p.name for p in VTU.glob("*.vtu"))
#: the fixtures meshio 5.3.5 reads on every supported Python. For a file with an AppendedData section it
#: decodes base64 from each array's offset to the section's end with one non-strict base64.b64decode, which
#: CPython 3.13.13 and 3.14.4 no longer stop at the first padded quad (gh-145264); every fixture's meshio
#: reading, those included, is checked against stored values in test_reference_exodus_vtu.py
MESHIO_LIVE_FIXTURES = [n for n in VTU_FIXTURES if b"<AppendedData" not in (VTU / n).read_bytes()]
#: Exodus TETRA sides as 1-based node positions, from the Exodus II manual's side table; typed here, not imported
EXODUS_TETRA_SIDES = {1: (1, 2, 4), 2: (2, 3, 4), 3: (1, 4, 3), 4: (1, 3, 2)}


def _rotated(face):
    k = int(np.argmin(face))
    return tuple(int(v) for v in np.roll(face, -k))


def _write(tmp_path, name, file_name="mesh.exo"):
    mesh, times, point_data, cell_data = case(name)
    return mesh, times, point_data, cell_data, write_exodus(mesh, tmp_path / file_name, times=times,
                                                            point_data=point_data, cell_data=cell_data)


# ---- X1, X2: round trips -------------------------------------------------------------------------------

@pytest.mark.parametrize("name", ["M1", "M2", "M3"])
def test_exodus_write_read_keeps_mesh_tags_and_variables(tmp_path, name):
    mesh, times, point_data, cell_data, first = _write(tmp_path, name)
    read = check(read_exodus(first))
    assert np.array_equal(read.nodes, mesh.nodes)
    assert np.array_equal(read.tetrahedra, mesh.tetrahedra) and np.array_equal(read.regions, mesh.regions)
    assert read.region_names == mesh.region_names and list(read.boundary_faces) == list(mesh.boundary_faces)
    for tag, faces in mesh.boundary_faces.items():
        assert [_rotated(f) for f in read.boundary_faces[tag]] == [_rotated(f) for f in faces], tag
        assert np.array_equal(read.boundary_nodes[tag], mesh.boundary_nodes[tag])
    got_times, got_points, got_cells = read_exodus_variables(first)
    assert got_times.tolist() == times
    assert list(got_points) == list(point_data) and list(got_cells) == list(cell_data)
    for name_, values in (*point_data.items(), *cell_data.items()):
        got = {**got_points, **got_cells}[name_]
        assert got.dtype == np.float64 and np.array_equal(got, values, equal_nan=True), name_
    assert np.isnan(got_points["temperature"][1, 3]) and got_cells["power_density"][2, 5] == 5e-324
    # X2: read -> write -> read
    second = write_exodus(read, tmp_path / "again.e", times=got_times, point_data=got_points, cell_data=got_cells)
    assert second.read_bytes() == first.read_bytes()
    again = read_exodus(second)
    for field in ("nodes", "tetrahedra", "regions"):
        assert np.array_equal(getattr(again, field), getattr(read, field))
    assert again.region_names == read.region_names
    for tag in read.boundary_faces:
        assert np.array_equal(again.boundary_faces[tag], read.boundary_faces[tag])
    for key, value in read.interfaces.items():
        assert np.array_equal(again.interfaces[key], value)


def test_a_mesh_without_variables_has_no_time_steps(tmp_path):
    mesh = case("M2")[0]
    path = write_exodus(mesh, tmp_path / "m.g")
    times, point_data, cell_data = read_exodus_variables(path)
    assert times.shape == (0,) and point_data == {} and cell_data == {}
    assert np.array_equal(read_exodus(path).tetrahedra, mesh.tetrahedra)


# ---- X4: the side table, independently -------------------------------------------------------------------

@pytest.mark.parametrize("name", ["M1", "M3"])
def test_side_sets_follow_the_documented_tetra_side_table(tmp_path, name):
    mesh, *_, path = _write(tmp_path, name)
    with netcdf_file(path, "r", mmap=False) as f:
        blocks = [np.array(f.variables[f"connect{k}"][:]) for k in range(1, len(mesh.region_names) + 1)]
        connect = np.concatenate(blocks)
        for j, (tag, faces) in enumerate(mesh.boundary_faces.items(), start=1):
            elements = np.array(f.variables[f"elem_ss{j}"][:])
            sides = np.array(f.variables[f"side_ss{j}"][:])
            rebuilt = [{int(connect[e - 1][p - 1]) - 1 for p in EXODUS_TETRA_SIDES[int(s)]}
                       for e, s in zip(elements, sides)]
            assert rebuilt == [set(face.tolist()) for face in faces], tag


# ---- X6: refusals ---------------------------------------------------------------------------------------

def _minimal(path, *, num_dim=3, elem_type=b"TETRA", connect=((1, 2, 3, 4),), side=1, element=1, coords=True,
             version=2):
    """A one-tetrahedron Exodus file with one side set, written with scipy, altered as asked."""
    connect = np.array(connect, dtype=np.int32)
    with netcdf_file(path, "w", version=version) as f:
        f.createDimension("time_step", None)
        for name, size in {"len_name": 33, "num_dim": num_dim, "num_nodes": 4, "num_elem": len(connect),
                           "num_el_blk": 1, "num_el_in_blk1": len(connect), "num_nod_per_el1": connect.shape[1],
                           "num_side_sets": 1, "num_side_ss1": 1}.items():
            f.createDimension(name, size)
        if coords:
            for k, c in enumerate("xyz"[:num_dim]):
                f.createVariable(f"coord{c}", "d", ("num_nodes",))[:] = np.eye(4, 3)[[3, 0, 1, 2]][:, k] if k < 3 else 0
        var = f.createVariable("connect1", "i", ("num_el_in_blk1", "num_nod_per_el1"))
        var[:] = connect
        var.elem_type = elem_type
        f.createVariable("elem_ss1", "i", ("num_side_ss1",))[:] = [element]
        f.createVariable("side_ss1", "i", ("num_side_ss1",))[:] = [side]
    return path


def test_the_minimal_file_reads(tmp_path):
    mesh = read_exodus(_minimal(tmp_path / "ok.exo"))
    assert len(mesh.tetrahedra) == 1 and list(mesh.boundary_faces) == ["sideset1"]


@pytest.mark.parametrize("change, message", [
    (dict(num_dim=2), "num_dim is 2"),
    (dict(elem_type=b"HEX8", connect=[[1, 2, 3, 4, 1, 2, 3, 4]]), "HEX8"),
    (dict(elem_type=b"TETRA10", connect=[[1, 2, 3, 4, 1, 2, 3, 4, 1, 2]]), "TETRA10"),
    (dict(elem_type=b"WEDGE6", connect=[[1, 2, 3, 4, 1, 2]]), "WEDGE6"),
    (dict(elem_type=b"TRI3", connect=[[1, 2, 3]]), "TRI3"),
    (dict(side=5), "side number 5"),
    (dict(element=2), "element 2, outside 1..1"),
    (dict(coords=False), "no coordinates"),
    (dict(connect=[[1, 2, 3, 9]]), "node number outside 1..4"),
])
def test_exodus_reader_refuses_by_name(tmp_path, change, message):
    path = _minimal(tmp_path / "bad.exo", **change)
    with pytest.raises(ValueError, match=message):
        read_exodus(path)


def test_exodus_reader_refuses_other_containers_and_damage(tmp_path):
    with pytest.raises(ValueError, match="netCDF-4/HDF5"):
        read_exodus(EXODUS / "meshio_netcdf4.exo")
    with pytest.raises(ValueError, match="CDF-5"):
        read_exodus(EXODUS / "cdf5.exo")
    (tmp_path / "text.exo").write_text("not a netCDF file\n")
    with pytest.raises(ValueError, match="not a netCDF file"):
        read_exodus(tmp_path / "text.exo")
    *_, path = _write(tmp_path, "M2")
    (tmp_path / "cut.exo").write_bytes(path.read_bytes()[:3000])
    with pytest.raises(ValueError, match="damaged or truncated|malformed"):
        read_exodus(tmp_path / "cut.exo")
    with pytest.raises(ValueError, match="damaged or truncated|malformed"):
        read_exodus_variables(tmp_path / "cut.exo")


def test_exodus_writer_refuses_before_creating_a_file(tmp_path):
    mesh, times, point_data, cell_data = case("M2")
    target = tmp_path / "x.exo"

    def refused(match, error=ValueError, m=mesh, **kwargs):
        with pytest.raises(error, match=match):
            write_exodus(m, target, **kwargs)
        assert not target.exists()

    refused("Exodus variables are scalars", times=times, point_data={"velocity": np.zeros((3, len(mesh.nodes), 3))})
    refused("must have shape", times=times, cell_data={"q": np.zeros((3, len(mesh.nodes)))})
    refused("finite", times=[0.0, np.inf, 1.0], point_data={"t": np.zeros((3, len(mesh.nodes)))})
    refused("variables need times", point_data={"t": np.zeros((1, len(mesh.nodes)))})
    refused("printable ASCII", times=times, point_data={"x" * 33: np.zeros((3, len(mesh.nodes)))})
    refused("printable ASCII", times=times, point_data={"température": np.zeros((3, len(mesh.nodes)))})
    refused("printable ASCII", times=times, point_data={"a\x00b": np.zeros((3, len(mesh.nodes)))})
    refused("printable ASCII", times=times, point_data={" padded": np.zeros((3, len(mesh.nodes)))})
    renamed = TetMesh(nodes=mesh.nodes, tetrahedra=mesh.tetrahedra, regions=mesh.regions,
                      region_names=["a" * 40], boundary_faces=mesh.boundary_faces)
    refused("region name", m=renamed)
    broken = TetMesh(nodes=mesh.nodes, tetrahedra=mesh.tetrahedra, regions=mesh.regions,
                     region_names=mesh.region_names,
                     boundary_faces={k: v for k, v in mesh.boundary_faces.items() if k != "z0"})
    refused("contract", m=broken)
    with pytest.raises(ValueError, match="must end in"):
        write_exodus(mesh, tmp_path / "x.nc")
    target.write_bytes(b"keep")
    with pytest.raises(FileExistsError):
        write_exodus(mesh, target)
    assert target.read_bytes() == b"keep"


# ---- V1, V2: our VTU exports ------------------------------------------------------------------------------

def _region_documents():
    """Documents of the region layouts the examples do not reach, from their own test modules."""
    from test_electric_regions import RIGHT_HALF, potentials, strip as electric_strip
    from test_joule_regions import SERIES, strip as joule_strip
    from test_thermal_axisymmetric_regions import cylinder, cylinder_transient
    return {"electric_regions": electric_strip([RIGHT_HALF], potentials(left=1.0, right=0.0)),
            "joule_regions": joule_strip(SERIES), "axisymmetric": cylinder(), "axisymmetric_transient": cylinder_transient()}


@pytest.fixture(scope="module")
def exports(tmp_path_factory):
    """Every export layout: one VTU per example or built document (transient ones at two times), the driven 3D
    centroid layout, every stored CAD record, and the files of a mode sweep collection."""
    meshio = pytest.importorskip("meshio", reason="install the export extra: pip install 'simcase[export]'")
    del meshio
    base = tmp_path_factory.mktemp("exports")
    documents = {n: BUILT_IN[n] for n in (
        "thermal_slab", "thermal_boundary", "thermal_regions", "transient_thermal_uniform",
        "transient_thermal_boundary", "transient_thermal_regions", "electric_rectangle", "joule_rectangle",
        "joule_temperature_regions", "elastic_plate", "thermoelastic_bar", "cavity_box", "cavity_lossy_slab",
        "vector_slab")}
    documents.update(_region_documents())
    files, layouts = [], set()
    for name, data in documents.items():
        fields = run(Document.from_dict(copy.deepcopy(data)), False).save(base / name) / "fields.npz"
        with np.load(fields) as saved:
            layout = str(saved["field_layout"])
            steps = len(saved["time"]) if "time" in saved.files and saved["time"].ndim == 1 else 0
        layouts.add(layout)
        if steps:
            files += [export.export_fields(fields, base / f"{name}_{k}.vtu", time_index=k) for k in (0, steps - 1)]
        else:
            files.append(export.export_fields(fields, base / f"{name}.vtu"))
    sweep = copy.deepcopy(BUILT_IN["slab_te_check"])
    sweep["study"] = {"type": "sweep", "parameter": "physics.em1.vacuum_wavelength",
                      "values": {"unit": "um", "values": [1.6, 1.5]}}
    sweep["results"] = {"plots": False}
    fields = run(Document.from_dict(sweep), False).save(base / "sweep") / "fields.npz"
    layouts.add(str(np.load(fields)["field_layout"]))
    pvd = export.export_sweep(fields, base / "sweep_pvd")
    files += sorted(pvd.parent.glob("*.vtu"))
    nodes = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
    driven = base / "driven.npz"
    np.savez_compressed(driven, node_coordinates=nodes, tetrahedra=np.array([[0, 1, 2, 3]]),
                        electric_field=np.array([[[1 + 2j, 3 - 4j, 0.5j]], [[-1, 0, 2 + 0.25j]]]),
                        ports=np.array(["a", "b"]), element_order=np.int64(2),
                        field_layout=np.array("em-driven3d-centroid-v1"))
    layouts.add("em-driven3d-centroid-v1")
    files.append(export.export_fields(driven, base / "driven.vtu"))
    records = json.loads((DATA / "cad_records_small.json").read_text())
    for name, record in sorted(records.items()):
        saved = isinstance(record["field"].get("temperature_k"), list)
        files.append(export.export_cad_record(record, base / f"cad_{name}.vtu", **({"time_index": 0} if saved else {})))
    return files, layouts


def test_the_exports_cover_every_supported_layout(exports):
    assert exports[1] == set(export.SUPPORTED_LAYOUTS)


def test_read_vtu_reads_every_export_as_meshio_does_and_write_vtu_gives_its_bytes(exports, tmp_path):
    """V1 and V2, for every file of the ``exports`` fixture."""
    import meshio
    for k, path in enumerate(exports[0]):
        data = export.read_vtu(path)
        theirs = meshio.read(path)
        assert np.array_equal(data.points, theirs.points), path.name
        assert [(t, c.tolist()) for t, c in data.cells] == [(c.type, c.data.tolist()) for c in theirs.cells], path.name
        assert list(data.point_data) == list(theirs.point_data) and list(data.cell_data) == list(theirs.cell_data)
        for name, value in theirs.point_data.items():
            assert data.point_data[name].dtype == value.dtype, (path.name, name)
            assert np.array_equal(data.point_data[name], value, equal_nan=True), (path.name, name)
        for name, value in theirs.cell_data.items():
            assert len(data.cell_data[name]) == len(value)
            for mine, other in zip(data.cell_data[name], value):
                assert mine.dtype == other.dtype and np.array_equal(mine, other, equal_nan=True), (path.name, name)
        assert data.field_data == export.read_field_data(path) and set(data.field_data) == {"units", "conventions"}
        again = export.write_vtu(data, tmp_path / f"again_{k}.vtu")
        assert again.read_bytes() == path.read_bytes(), path.name


# ---- V3 (meshio, live) and V2 on the files VTK wrote; VTK's own readings and meshio's stored readings of
# every fixture are compared in test_reference_exodus_vtu.py ---------------------------------------------

@pytest.mark.parametrize("name", MESHIO_LIVE_FIXTURES)
def test_vtk_written_vtu_files_read_as_meshio_reads_them(name):
    meshio = pytest.importorskip("meshio", reason="install the export extra: pip install 'simcase[export]'")
    data = export.read_vtu(VTU / name)
    theirs = meshio.read(VTU / name)
    assert np.array_equal(theirs.points, data.points)
    # meshio stores wedges in its own node order (VTK nodes 0, 2, 1, 3, 5, 4); read_vtu keeps VTK's
    assert [(c.type, c.data.tolist()) for c in theirs.cells] == \
        [(t, (b[:, [0, 2, 1, 3, 5, 4]] if t == "wedge" else b).tolist()) for t, b in data.cells]
    assert list(theirs.point_data) == list(data.point_data) and list(theirs.cell_data) == list(data.cell_data)
    # same numeric type; read_vtu gives native byte order where meshio keeps a big-endian file's
    native = lambda dtype: dtype.newbyteorder("=")  # noqa: E731
    for array_name, value in theirs.point_data.items():
        assert native(value.dtype) == data.point_data[array_name].dtype
        assert np.array_equal(value, data.point_data[array_name])
    for array_name, value in theirs.cell_data.items():
        assert all(native(a.dtype) == b.dtype and np.array_equal(a, b) for a, b in zip(value, data.cell_data[array_name]))


@pytest.mark.parametrize("name", VTU_FIXTURES)
def test_vtk_written_files_round_trip_through_write_vtu(tmp_path, name):
    """V2 for VTK's files: what write_vtu writes reads back the same, wedges in VTK's node order included."""
    pytest.importorskip("meshio")
    data = export.read_vtu(VTU / name)
    again = export.read_vtu(export.write_vtu(data, tmp_path / "again.vtu"))
    assert np.array_equal(again.points, data.points)
    assert [(t, b.tolist()) for t, b in again.cells] == [(t, b.tolist()) for t, b in data.cells]
    for key in ("point_data", "cell_data"):
        mine, other = getattr(data, key), getattr(again, key)
        assert list(mine) == list(other)
        for array_name in mine:
            a = mine[array_name] if key == "point_data" else np.concatenate(mine[array_name])
            b = other[array_name] if key == "point_data" else np.concatenate(other[array_name])
            assert a.dtype == b.dtype and np.array_equal(a, b, equal_nan=True), (name, array_name)


# ---- V4: refusals ---------------------------------------------------------------------------------------

def _edited(tmp_path, source, old, new, count=1):
    raw = (VTU / source).read_bytes()
    assert raw.count(old) >= 1, (source, old)
    path = tmp_path / f"edited_{source}"
    path.write_bytes(raw.replace(old, new, count))
    return path


@pytest.mark.parametrize("source, old, new, message", [
    ("ascii.vtu", b'type="UnstructuredGrid"', b'type="PolyData"', "VTKFile type 'PolyData'"),
    ("binary_zlib.vtu", b'compressor="vtkZLibDataCompressor"', b'compressor="vtkLZ4DataCompressor"',
     "vtkLZ4DataCompressor"),
    ("binary_zlib.vtu", b'compressor="vtkZLibDataCompressor"', b'compressor="vtkLZMADataCompressor"',
     "vtkLZMADataCompressor"),
    ("ascii.vtu", b'NumberOfPoints="30"', b'NumberOfPoints="31"', "tuples, expected 31"),
    ("ascii.vtu", b'type="Float32" Name="temperature"', b'type="String" Name="temperature"', "type 'String'"),
    ("ascii.vtu", b'header_type="UInt32"', b'header_type="UInt16"', "header_type 'UInt16'"),
])
def test_read_vtu_refuses_by_name(tmp_path, source, old, new, message):
    with pytest.raises(ValueError, match=message):
        export.read_vtu(_edited(tmp_path, source, old, new))


def _ascii_array(name):
    raw = (VTU / "ascii.vtu").read_bytes()
    start = raw.index(f'Name="{name}"'.encode())
    body = raw.index(b">", start) + 1
    return raw, body, raw.index(b"</DataArray>", body)


@pytest.mark.parametrize("code, word", [(7, "VTK_POLYGON"), (42, "VTK_POLYHEDRON"), (24, "VTK_QUADRATIC_TETRA"),
                                        (99, "VTK cell type 99")])
def test_read_vtu_refuses_cell_types_by_name(tmp_path, code, word):
    raw, body, end = _ascii_array("types")
    values = raw[body:end].split()
    values[0] = str(code).encode()
    path = tmp_path / "types.vtu"
    path.write_bytes(raw[:body] + b"\n" + b" ".join(values) + b"\n" + raw[end:])
    with pytest.raises(ValueError, match=word):
        export.read_vtu(path)


def test_read_vtu_refuses_damaged_files(tmp_path):
    raw, body, end = _ascii_array("offsets")
    values = raw[body:end].split()
    values[-1] = str(int(values[-1]) + 1).encode()
    (tmp_path / "offsets.vtu").write_bytes(raw[:body] + b" ".join(values) + raw[end:])
    with pytest.raises(ValueError, match="offsets do not match"):
        export.read_vtu(tmp_path / "offsets.vtu")
    raw, body, end = _ascii_array("connectivity")
    values = raw[body:end].split()
    values[0] = b"30"
    (tmp_path / "range.vtu").write_bytes(raw[:body] + b" ".join(values) + raw[end:])
    with pytest.raises(ValueError, match="node number outside 0..29"):
        export.read_vtu(tmp_path / "range.vtu")
    raw = (VTU / "binary_zlib.vtu").read_bytes()
    at = raw.index(b'format="binary"')
    at = raw.index(b">", at) + 1
    while raw[at:at + 1].isspace():
        at += 1
    (tmp_path / "base64.vtu").write_bytes(raw[:at] + b"!!" + raw[at + 2:])
    with pytest.raises(ValueError, match="damaged base64"):
        export.read_vtu(tmp_path / "base64.vtu")
    raw = (VTU / "appended_raw_zlib_uint64.vtu").read_bytes()
    cut = raw.rindex(b"</AppendedData>")
    (tmp_path / "zlib.vtu").write_bytes(raw[:cut - 200] + raw[cut:])
    with pytest.raises(ValueError, match="truncated|damaged zlib"):
        export.read_vtu(tmp_path / "zlib.vtu")
    raw = (VTU / "ascii.vtu").read_bytes()
    piece = raw[raw.index(b"<Piece"):raw.index(b"</Piece>") + len(b"</Piece>")]
    (tmp_path / "pieces.vtu").write_bytes(raw.replace(piece, piece + piece, 1))
    with pytest.raises(ValueError, match="2 pieces"):
        export.read_vtu(tmp_path / "pieces.vtu")


def test_write_vtu_refuses_other_field_data_and_existing_files(tmp_path):
    pytest.importorskip("meshio")
    data = export.read_vtu(VTU / "ascii.vtu")
    data.field_data = {"other": np.arange(3)}
    with pytest.raises(ValueError, match="beside units and conventions only"):
        export.write_vtu(data, tmp_path / "x.vtu")
    data.field_data = {}
    target = tmp_path / "taken.vtu"
    target.write_bytes(b"keep")
    with pytest.raises(FileExistsError):
        export.write_vtu(data, target)
    assert target.read_bytes() == b"keep"


# ---- B1: the base install -------------------------------------------------------------------------------

def test_exodus_and_read_vtu_work_without_meshio_and_write_vtu_names_the_extra(tmp_path):
    script = f"""
import sys
sys.modules["meshio"] = None
sys.modules["netCDF4"] = None
import numpy as np
from exodus_cases import case
from simcase.mesh_formats import read_exodus, read_exodus_variables, write_exodus
from simcase.export import read_vtu, write_vtu
mesh, times, point_data, cell_data = case("M1")
path = write_exodus(mesh, {str(tmp_path / 'm.exo')!r}, times=times, point_data=point_data, cell_data=cell_data)
read = read_exodus(path)
assert np.array_equal(read.nodes, mesh.nodes) and np.array_equal(read.tetrahedra, mesh.tetrahedra)
assert np.array_equal(read_exodus_variables(path)[2]["von_mises"], cell_data["von_mises"])
data = read_vtu({str(VTU / 'ascii.vtu')!r})
assert len(data.points) == 30 and len(data.cells) == 9
try:
    write_vtu(data, {str(tmp_path / 'w.vtu')!r})
except ImportError as error:
    print("ImportError", error)
"""
    environment = {**os.environ, "PYTHONPATH": os.pathsep.join(
        filter(None, [str(Path(__file__).parent), os.environ.get("PYTHONPATH")]))}
    done = subprocess.run([sys.executable, "-c", script], cwd=ROOT, capture_output=True, text=True, env=environment)
    assert done.returncode == 0, done.stderr
    assert "ImportError export needs meshio: pip install 'simcase[export]'" in done.stdout
    assert not (tmp_path / "w.vtu").exists()


def test_importing_the_readers_imports_neither_meshio_nor_netcdf4():
    done = subprocess.run([sys.executable, "-c", "import sys, simcase.export, simcase.mesh_formats; "
                           "print(sorted(m for m in ('meshio', 'netCDF4', 'h5py') if m in sys.modules))"],
                          cwd=ROOT, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert done.stdout.strip() == "[]"


# ---- V5: quadratic edges and triangles (VTK 21 and 22) ---------------------------------------------------

#: a hand-written ascii VTU after VTK's XML format: one quadratic triangle (VTK 22: vertices 0, 1, 2, then the
#: midpoints of (0, 1), (1, 2), (2, 0)), one quadratic edge (VTK 21: ends 0, 1, then the midpoint) and one line
QUADRATIC_ASCII = b"""<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian" header_type="UInt32">
  <UnstructuredGrid>
    <Piece NumberOfPoints="6" NumberOfCells="3">
      <PointData>
        <DataArray type="Float64" Name="u" format="ascii">0 1 2 0.5 1.5 1</DataArray>
      </PointData>
      <CellData>
        <DataArray type="Int64" Name="tag" format="ascii">7 8 9</DataArray>
      </CellData>
      <Points>
        <DataArray type="Float64" NumberOfComponents="3" format="ascii">0 0 0 1 0 0 0 1 0 0.5 0 0 0.5 0.5 0 0 0.5 0</DataArray>
      </Points>
      <Cells>
        <DataArray type="Int64" Name="connectivity" format="ascii">0 1 2 3 4 5 0 1 3 1 2</DataArray>
        <DataArray type="Int64" Name="offsets" format="ascii">6 9 11</DataArray>
        <DataArray type="UInt8" Name="types" format="ascii">22 21 3</DataArray>
      </Cells>
    </Piece>
  </UnstructuredGrid>
</VTKFile>
"""


def test_read_vtu_reads_quadratic_edges_and_triangles_in_vtk_order(tmp_path):
    path = tmp_path / "quadratic.vtu"
    path.write_bytes(QUADRATIC_ASCII)
    data = export.read_vtu(path)
    assert [(kind, block.tolist()) for kind, block in data.cells] == [
        ("triangle6", [[0, 1, 2, 3, 4, 5]]), ("line3", [[0, 1, 3]]), ("line", [[1, 2]])]
    assert data.cell_data["tag"][0].tolist() == [7] and data.cell_data["tag"][2].tolist() == [9]
    assert data.point_data["u"].tolist() == [0, 1, 2, 0.5, 1.5, 1]
    # the offsets must follow the quadratic widths: a triangle6 counted as 3 nodes is refused
    path.write_bytes(QUADRATIC_ASCII.replace(b">6 9 11<", b">3 6 8<"))
    with pytest.raises(ValueError, match="offsets do not match"):
        export.read_vtu(path)


def test_quadratic_cells_written_by_write_vtu_read_as_meshio_reads_them_and_round_trip(tmp_path):
    meshio = pytest.importorskip("meshio", reason="install the export extra: pip install 'simcase[export]'")
    rng = np.random.default_rng(22)
    points = np.column_stack([rng.random((9, 2)), np.zeros(9)])
    cells = [("triangle6", np.array([[0, 1, 2, 3, 4, 5], [1, 6, 2, 7, 8, 4]])), ("line3", np.array([[0, 1, 3]])),
             ("line", np.array([[2, 0], [6, 1]]))]
    data = export.VtuData(points, cells, {"u": rng.random(9), "v": rng.random((9, 2))},
                          {"q": [rng.random(2), rng.random(1), rng.random(2)]},
                          {"units": {"u": "K"}, "conventions": {}})
    first = export.write_vtu(data, tmp_path / "a.vtu")
    ours, theirs = export.read_vtu(first), meshio.read(first)
    assert [(k, b.tolist()) for k, b in ours.cells] == [(c.type, c.data.tolist()) for c in theirs.cells]
    assert [(k, b.tolist()) for k, b in ours.cells] == [(k, b.tolist()) for k, b in cells]
    assert ours.points.tobytes() == theirs.points.tobytes() == points.tobytes()
    for name in ("u", "v"):
        assert ours.point_data[name].tobytes() == theirs.point_data[name].tobytes() == data.point_data[name].tobytes()
    assert [b.tobytes() for b in ours.cell_data["q"]] == [b.tobytes() for b in theirs.cell_data["q"]]
    assert ours.field_data == {"units": {"u": "K"}, "conventions": {}}
    assert export.write_vtu(ours, tmp_path / "b.vtu").read_bytes() == first.read_bytes()


def test_write_vtu_keeps_numeric_field_data_beside_the_units_bit_for_bit(tmp_path):
    """A numeric FieldData array beside units and conventions is written in ASCII (doubles with repr) and read_vtu
    gives the same bits and type back: NaN, inf and -0.0, int8 and int64, and a 2D array's components."""
    pytest.importorskip("meshio")
    data = export.read_vtu(VTU / "ascii.vtu")
    data.field_data = {"units": {"gap": "m"}, "conventions": {"sets": {"gap": "contact_nodes"}},
                       "gap": np.array([0.1, -0.0, np.nan, np.inf, -np.inf, 5e-324]),
                       "state": np.array([1, 0, -1], dtype=np.int8), "ids": np.array([7, 2**40], dtype=np.int64),
                       "pairs": np.array([[0, 1], [2, 3]], dtype=np.int64)}
    back = export.read_vtu(export.write_vtu(data, tmp_path / "x.vtu")).field_data
    assert back["units"] == {"gap": "m"} and back["conventions"] == {"sets": {"gap": "contact_nodes"}}
    for name in ("gap", "state", "ids", "pairs"):
        want = data.field_data[name]
        got = np.asarray(back[name]).reshape(want.shape)
        assert got.dtype == want.dtype, name
        assert np.array_equal(got.view(np.uint8), want.view(np.uint8)), name
