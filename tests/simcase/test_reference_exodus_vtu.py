# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Exodus II and VTU readings of other tools, as stored values (docs/stored-reference-values.md).

The records in tests/simcase/reference_values/vtk/ hold what VTK 9.5.2, meshio 5.3.5 and netCDF4 1.7.2 read,
once, in a separate study environment, from the Exodus files simcase writes for the cases M1-M3
(exodus_simcase_files.json, digests of canonical arrays), from the Exodus fixtures in data/exodus
(exodus_foreign_files.json) and from the VTU fixtures VTK wrote in data/vtu (vtu_written_by_vtk.json).
tests/simcase/reference_values/meshio/vtu_read_by_meshio.json holds what meshio 5.3.5 reads from the same VTU
fixtures, made by the generator beside it on CPython 3.12: from CPython 3.13.13 and 3.14.4 (gh-145264) meshio
5.3.5 cannot read files with an AppendedData section. None of those tools is imported here.
"""

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.io import netcdf_file

from exodus_cases import case, digest, sorted_triples
from meshine import check
from reference_loader import load_reference
from simcase import export
from simcase.mesh_formats import read_exodus, read_exodus_variables, write_exodus

HERE = Path(__file__).parent
RECORDS = HERE / "reference_values" / "vtk"
OURS = load_reference(RECORDS / "exodus_simcase_files.json")
FOREIGN = load_reference(RECORDS / "exodus_foreign_files.json")
VTU_RECORD = load_reference(RECORDS / "vtu_written_by_vtk.json")
MESHIO_RECORD = load_reference(HERE / "reference_values" / "meshio" / "vtu_read_by_meshio.json")


def _hex(name, ref=OURS):
    return bytes(ref.arrays[name]).hex()


def _text(name, ref=OURS):
    return json.loads(bytes(ref.arrays[name]).decode("utf-8"))


# ---- X3: our files, read by VTK and meshio -------------------------------------------------------------

@pytest.mark.parametrize("name", ["M1", "M2", "M3"])
def test_vtk_and_meshio_read_our_exodus_files_as_we_do(tmp_path, name):
    mesh, times, point_data, cell_data = case(name)
    path = write_exodus(mesh, tmp_path / "mesh.exo", times=times, point_data=point_data, cell_data=cell_data)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == OURS.inputs["files_sha256"][name], \
        "the writer's bytes changed: the stored VTK/meshio readings no longer apply"
    read = read_exodus(path)
    got_times, got_points, got_cells = read_exodus_variables(path)
    p = f"vtk__{name}__"
    # vtkExodusIIReader returns coordinates as float32: ours rounded to float32 give its bits exactly; meshio
    # below compares the float64 values
    assert digest(read.nodes.astype(np.float32), "<f4") == _hex(p + "points_float32_sha256")
    assert digest(read.tetrahedra, "<i8") == _hex(p + "tetrahedra_sha256")
    assert digest(read.regions, "<i8") == _hex(p + "regions_sha256")
    assert read.region_names == _text(p + "block_names_utf8_json")
    assert list(read.boundary_faces) == _text(p + "side_set_names_utf8_json")
    for tag, faces in read.boundary_faces.items():
        assert digest(sorted_triples(faces), "<i8") == _hex(p + f"side_set__{tag}_sha256"), tag
        assert digest(read.boundary_nodes[tag], "<i8") == _hex(p + f"node_set__{tag}_sha256"), tag
    assert got_times.tolist() == OURS.arrays[p + "times"].tolist() == times
    for key, values in got_points.items():
        assert digest(values, "<f8") == _hex(p + f"point__{key}_sha256"), key
    for key, values in got_cells.items():
        assert digest(values, "<f8") == _hex(p + f"cell__{key}_sha256"), key
    assert sorted(k for k in OURS.arrays if k.startswith(p + "point__")) == \
        sorted(p + f"point__{k}_sha256" for k in got_points)
    # meshio 5.3: first time step only; blocks, element-variable blocks and node-set names in the order their
    # variables appear in the file, not by number (scipy's writer orders variables by size)
    q = f"meshio__{name}__"
    with netcdf_file(path, "r", mmap=False) as f:
        names = list(f.variables)
    block_order = [int(k[7:]) - 1 for k in names if k.startswith("connect")]
    stored_order = np.concatenate([np.flatnonzero(read.regions == i) for i in block_order])
    assert digest(read.nodes, "<f8") == _hex(q + "points_sha256")
    assert digest(read.tetrahedra[stored_order], "<i8") == _hex(q + "tetra_sha256")
    tags = list(read.boundary_nodes)
    meshio_name = {tags[int(key[7:]) - 1]: tags[k] for k, key in enumerate(k for k in names if k.startswith("node_ns"))}
    for tag, members in read.boundary_nodes.items():
        assert digest(members, "<i8") == _hex(q + f"point_set__{meshio_name[tag]}_sha256"), tag
    for key, values in got_points.items():
        assert digest(values[0], "<f8") == _hex(q + f"point__{key}_sha256"), key
    for i, (key, values) in enumerate(got_cells.items(), start=1):
        order = [int(k.rsplit("eb", 1)[1]) - 1 for k in names if k.startswith(f"vals_elem_var{i}eb")]
        assert digest(np.concatenate([values[0][read.regions == b] for b in order]), "<f8") == \
            _hex(q + f"cell__{key}_sha256"), key


# ---- X5: Exodus files other programs wrote ---------------------------------------------------------------

EXODUS = HERE / "data" / "exodus"


@pytest.mark.parametrize("name", sorted(FOREIGN.inputs["fixtures_sha256"]))
def test_foreign_exodus_files_read_like_vtk_meshio_and_netcdf4_read_them(name):
    path = EXODUS / name
    assert hashlib.sha256(path.read_bytes()).hexdigest() == FOREIGN.inputs["fixtures_sha256"][name]
    key = name.removesuffix(".exo")
    a = FOREIGN.arrays
    read = read_exodus(path)
    times, point_data, cell_data = read_exodus_variables(path)
    v = f"vtk__{key}__"
    assert np.array_equal(read.nodes.astype(np.float32), a[v + "points_float32"])
    theirs = a[v + "tetrahedra"]
    if key == "api_cdf2":
        flipped = FOREIGN.inputs["negatively_oriented_mesh_tetrahedron"]
        assert np.flatnonzero(np.any(read.tetrahedra != theirs, axis=1)).tolist() == [flipped]
        assert np.array_equal(read.tetrahedra[flipped], theirs[flipped][[0, 1, 3, 2]])
        check(read)
        assert read.region_names == ["block7", "block3"]           # file order; VTK lists blocks by id
        with netcdf_file(path, "r", mmap=False) as f:               # the float64 values, read directly
            assert np.array_equal(read.nodes, np.array(f.variables["coord"][:]).T)
    else:
        assert np.array_equal(read.tetrahedra, theirs)
        m = f"meshio__{key}__"
        assert np.array_equal(read.nodes, a[m + "points"]) and np.array_equal(read.tetrahedra, a[m + "tetra"])
        assert sorted(k for k in a if k.startswith(m + "point_set__"))      # meshio read the node sets
    ids = [int(n[len("block"):]) for n in read.region_names]
    assert np.array_equal(np.array(ids)[read.regions], a[v + "region_block_ids"])
    sets = {k[len(v + "side_set__"):]: a[k] for k in a if k.startswith(v + "side_set__")}
    assert {name_[len("sideset"):]: sorted_triples(f).tolist() for name_, f in read.boundary_faces.items()} == \
        {k: f.tolist() for k, f in sets.items()}
    n = f"netcdf4__{key}__"
    assert times.tolist() == a[v + "times"].tolist() == a[n + "times"].tolist()
    assert sorted(point_data) == sorted(k[len(n + "point__"):] for k in a if k.startswith(n + "point__"))
    assert sorted(cell_data) == sorted(k[len(n + "cell__"):] for k in a if k.startswith(n + "cell__"))
    for var, values in point_data.items():
        assert np.array_equal(values, a[n + f"point__{var}"]), var
    for var, values in cell_data.items():
        assert np.array_equal(values, a[n + f"cell__{var}"]), var


# ---- V3: VTU files VTK wrote, as VTK reads them ------------------------------------------------------------

VTU = HERE / "data" / "vtu"
VTK_CELLS = {1: "vertex", 3: "line", 5: "triangle", 9: "quad", 10: "tetra", 12: "hexahedron", 13: "wedge", 14: "pyramid"}


@pytest.mark.parametrize("name", sorted(VTU_RECORD.inputs["fixtures_sha256"]))
def test_vtk_written_vtu_files_read_as_vtk_reads_them(name):
    path = VTU / name
    assert hashlib.sha256(path.read_bytes()).hexdigest() == VTU_RECORD.inputs["fixtures_sha256"][name]
    a, p = VTU_RECORD.arrays, f"vtk__{name.removesuffix('.vtu')}__"
    data = export.read_vtu(path)
    assert data.points.dtype == a[p + "points"].dtype and np.array_equal(data.points, a[p + "points"])
    mine = [(t, row) for t, block in data.cells for row in block.tolist()]
    offsets = np.concatenate([[0], a[p + "offsets"]])
    theirs = [(VTK_CELLS[int(t)], a[p + "connectivity"][offsets[k]:offsets[k + 1]].tolist())
              for k, t in enumerate(a[p + "cell_types"])]
    assert mine == theirs
    assert [t for t, _ in data.cells] == ["tetra", "hexahedron", "triangle", "wedge", "pyramid", "quad", "line",
                                          "vertex", "tetra"]
    stored_points = {k[len(p + "point__"):] for k in a if k.startswith(p + "point__")}
    stored_cells = {k[len(p + "cell__"):] for k in a if k.startswith(p + "cell__")}
    assert set(data.point_data) == stored_points and set(data.cell_data) == stored_cells
    for array_name, values in data.point_data.items():
        expected = a[p + f"point__{array_name}"]
        assert values.dtype == expected.dtype and np.array_equal(values, expected), array_name
    for array_name, blocks in data.cell_data.items():
        values, expected = np.concatenate(blocks), a[p + f"cell__{array_name}"]
        assert values.dtype == expected.dtype and np.array_equal(values, expected), array_name


def _meshio_reading(stem):
    """``(points, [(type, nodes)], {name: array}, {name: [array per block]})`` of the stored meshio reading,
    in meshio's order (the indices in the array names)."""
    a, p = MESHIO_RECORD.arrays, f"meshio__{stem}__"
    rest = {k[len(p):]: v for k, v in a.items() if k.startswith(p)}
    cells = sorted((int(k.split("__")[1]), k.split("__")[2], v) for k, v in rest.items() if k.startswith("cells__"))
    points = sorted((int(k.split("__")[1]), k.split("__")[2], v) for k, v in rest.items() if k.startswith("point__"))
    blocks = sorted((int(k.split("__")[1]), k.split("__")[2], int(k.split("__")[3]), v)
                    for k, v in rest.items() if k.startswith("cell__"))
    cell_data = {}
    for _, name, _, value in blocks:
        cell_data.setdefault(name, []).append(value)
    assert set(rest) == {"points"} | {f"cells__{k}__{t}" for k, t, _ in cells} | \
        {f"point__{i}__{n}" for i, n, _ in points} | {f"cell__{i}__{n}__{k}" for i, n, k, _ in blocks}
    return rest["points"], [(t, v) for _, t, v in cells], {n: v for _, n, v in points}, cell_data


@pytest.mark.parametrize("name", sorted(MESHIO_RECORD.inputs["fixtures_sha256"]))
def test_vtk_written_vtu_files_read_as_the_stored_meshio_readings(name):
    """V3 on every VTU fixture against meshio's stored readings: the checks of
    test_exodus_vtu.py::test_vtk_written_vtu_files_read_as_meshio_reads_them, which reads meshio live only
    for the fixtures without an AppendedData section."""
    path = VTU / name
    assert hashlib.sha256(path.read_bytes()).hexdigest() == MESHIO_RECORD.inputs["fixtures_sha256"][name]
    points, cells, point_data, cell_data = _meshio_reading(name.removesuffix(".vtu"))
    data = export.read_vtu(path)
    assert np.array_equal(points, data.points)
    # meshio stores wedges in its own node order (VTK nodes 0, 2, 1, 3, 5, 4); read_vtu keeps VTK's
    assert [(t, b.tolist()) for t, b in cells] == \
        [(t, (b[:, [0, 2, 1, 3, 5, 4]] if t == "wedge" else b).tolist()) for t, b in data.cells]
    assert list(point_data) == list(data.point_data) and list(cell_data) == list(data.cell_data)
    # same numeric type; read_vtu gives native byte order where meshio keeps a big-endian file's
    native = lambda dtype: dtype.newbyteorder("=")  # noqa: E731
    for array_name, value in point_data.items():
        assert native(value.dtype) == data.point_data[array_name].dtype
        assert np.array_equal(value, data.point_data[array_name])
    for array_name, value in cell_data.items():
        assert len(value) == len(data.cell_data[array_name])
        assert all(native(a.dtype) == b.dtype and np.array_equal(a, b) for a, b in zip(value, data.cell_data[array_name]))
