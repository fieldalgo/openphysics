# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""XDMF export of saved fields and Studio CAD records (simcase[export], XML data inline, no h5py).

Each XDMF file is read twice, by meshio's ``TimeSeriesReader`` and by an ``xml.etree`` parse written
here, and compared bit for bit with the VTU or ``.pvd`` export of the same result read by meshio.
Every test runs with ``h5py`` unimportable.
"""

import copy
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

import numpy as np
import pytest

from simcase import Document, examples, export, run

meshio = pytest.importorskip("meshio", reason="install the export extra: pip install 'simcase[export]'")
EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
RECORDS = json.loads((Path(__file__).parent / "data" / "cad_records_small.json").read_text())


@pytest.fixture(autouse=True)
def no_h5py(monkeypatch):
    """C11: XDMF needs no h5py; ``import h5py`` raises ImportError in every test here."""
    monkeypatch.setitem(sys.modules, "h5py", None)


def _saved(tmp_path, document, name):
    out = run(document, False).save(tmp_path / name)
    return out / "fields.npz"


def _example(tmp_path, file_name):
    return _saved(tmp_path, Document.load(EXAMPLES / file_name), file_name.removesuffix(".json"))


def _mode_sweep(tmp_path):
    d = copy.deepcopy(examples.SLAB_TE_CHECK)
    d["geometry"]["shapes"][0]["element_size"] = "0.03 um"
    d["mesh"] = {"element_size": "0.12 um"}
    d["results"] = {"plots": False}
    d["study"] = {"type": "sweep", "parameter": "physics.em1.vacuum_wavelength",
                  "values": {"unit": "um", "values": [1.6, 1.5]}}
    return _saved(tmp_path, Document.from_dict(d), "sweep")


def _vtu_frames(path):
    """``[(time, meshio.Mesh)]`` of a VTU (time 0) or of every file of a ``.pvd`` collection."""
    path = Path(path)
    if path.suffix == ".vtu":
        return [(0.0, meshio.read(path), path)]
    return [(float(d.get("timestep")), meshio.read(path.parent / d.get("file")), path.parent / d.get("file"))
            for d in ET.parse(path).getroot().iter("DataSet")]


def _values(item):
    kind = float if item.get("DataType") == "Float" else int
    dims = [int(d) for d in item.get("Dimensions").split()]
    return np.array([kind(t) for t in item.text.split()]).reshape(dims)


def _etree(path):
    """Independent read: (points, cells, [(time, {name: (center, values)})]) from the XML alone."""
    domain = ET.parse(path).getroot().find("Domain")
    grid = next(g for g in domain.iter("Grid") if g.get("GridType") == "Uniform")
    points = _values(grid.find("Geometry/DataItem"))
    cells = _values(grid.find("Topology/DataItem"))
    collection = next(g for g in domain.iter("Grid") if g.get("GridType") == "Collection")
    steps = []
    for step in collection.findall("Grid"):
        arrays = {a.get("Name"): (a.get("Center"), _values(a.find("DataItem"))) for a in step.findall("Attribute")}
        steps.append((float(step.find("Time").get("Value")), arrays))
    return points, cells, steps


def _assert_same(xdmf, reference, cell_type):
    """C10: meshio's and the etree reading of ``xdmf`` equal the VTU frames bit for bit."""
    frames = _vtu_frames(reference)
    with meshio.xdmf.TimeSeriesReader(xdmf) as reader:
        points, cells = reader.read_points_cells()
        assert reader.num_steps == len(frames)
        for k, (time, mesh, _) in enumerate(frames):
            t, point_data, cell_data = reader.read_data(k)
            assert t == time
            assert np.array_equal(points, mesh.points)
            assert [c.type for c in cells] == [cell_type] and np.array_equal(cells[0].data, mesh.cells_dict[cell_type])
            assert set(point_data) == set(mesh.point_data) and set(cell_data) == set(mesh.cell_data)
            for name, value in mesh.point_data.items():
                assert np.array_equal(point_data[name], value, equal_nan=True), name
            for name, value in mesh.cell_data.items():
                assert np.array_equal(cell_data[name][0], value[0], equal_nan=True), name
    points, cells, steps = _etree(xdmf)
    assert len(steps) == len(frames)
    for (t, arrays), (time, mesh, _) in zip(steps, frames):
        assert t == time and np.array_equal(points, mesh.points)
        assert np.array_equal(cells, mesh.cells_dict[cell_type])
        expected = {**{n: ("Node", v) for n, v in mesh.point_data.items()},
                    **{n: ("Cell", v[0]) for n, v in mesh.cell_data.items()}}
        assert set(arrays) == set(expected)
        for name, (center, value) in expected.items():
            assert arrays[name][0] == center, name
            assert np.array_equal(arrays[name][1].reshape(value.shape), value, equal_nan=True), name
    # the unit block covers the union of the steps' arrays and equals the FieldData of the step holding all
    block = export.read_field_data(xdmf)
    names = set().union(*({*m.point_data, *m.cell_data} for _, m, _ in frames))
    full = [path for _, m, path in frames if {*m.point_data, *m.cell_data} == names]
    assert full, "no step holds every array"
    assert block == export.read_field_data(full[0])
    # C11: one self-contained file, no HDF5 or binary side files
    assert sorted(p.name for p in Path(xdmf).parent.iterdir()) == [Path(xdmf).name]


def test_transient_heat_writes_every_stored_time(tmp_path):
    fields = _example(tmp_path, "transient_thermal_uniform.json")
    pvd = export.export_time_series(fields, tmp_path / "pvd")
    (tmp_path / "x").mkdir()
    xdmf = export.export_xdmf(fields, tmp_path / "x" / "heat.xdmf")
    with np.load(fields) as saved:
        times = saved["time"].tolist()
    assert [t for t, _ in _etree(xdmf)[2]] == times and len(times) > 2
    _assert_same(xdmf, pvd, "triangle")


@pytest.mark.parametrize("example, cell_type", [("thermal_slab.json", "triangle"), ("cavity_box.json", "tetra")])
def test_a_result_without_steps_is_one_step_at_time_zero(tmp_path, example, cell_type):
    fields = _example(tmp_path, example)
    vtu = export.export_fields(fields, tmp_path / "view.vtu")
    (tmp_path / "x").mkdir()
    xdmf = export.export_xdmf(fields, tmp_path / "x" / "view.xdmf")
    _assert_same(xdmf, vtu, cell_type)


def test_a_mode_sweep_writes_every_study_point_at_its_wavelength(tmp_path):
    fields = _mode_sweep(tmp_path)
    pvd = export.export_sweep(fields, tmp_path / "pvd")
    (tmp_path / "x").mkdir()
    xdmf = export.export_xdmf(fields, tmp_path / "x" / "modes.xdmf")
    assert [t for t, _ in _etree(xdmf)[2]] == [1.6e-6, 1.5e-6]
    _assert_same(xdmf, pvd, "triangle")


def test_a_transient_cad_record_writes_every_saved_time(tmp_path):
    record = RECORDS["transient_heat"]
    pvd = export.export_cad_time_series(record, tmp_path / "pvd")
    (tmp_path / "x").mkdir()
    xdmf = export.export_cad_xdmf(record, tmp_path / "x" / "run.xdmf")
    assert [t for t, _ in _etree(xdmf)[2]] == record["field"]["saved_s"]
    _assert_same(xdmf, pvd, "tetra")


@pytest.mark.parametrize("name", ["electric", "joule_insulating_bonded"])
def test_a_steady_cad_record_is_one_step(tmp_path, name):
    record = RECORDS[name]
    vtu = export.export_cad_record(record, tmp_path / "run.vtu")
    (tmp_path / "x").mkdir()
    xdmf = export.export_cad_xdmf(record, tmp_path / "x" / "run.xdmf")
    _assert_same(xdmf, vtu, "tetra")


def test_refusals_write_nothing(tmp_path):
    fields = _example(tmp_path, "thermal_slab.json")
    with pytest.raises(ValueError, match=r"\.xdmf"):
        export.export_xdmf(fields, tmp_path / "view.h5")
    target = tmp_path / "taken.xdmf"
    target.write_bytes(b"keep")
    with pytest.raises(FileExistsError):
        export.export_xdmf(fields, target)
    with pytest.raises(FileExistsError):
        export.export_cad_xdmf(RECORDS["electric"], target)
    assert target.read_bytes() == b"keep"
    old = tmp_path / "old.npz"
    np.savez(old, field_layout=np.array("thermal2d-p1-node-cell-v1"))
    with pytest.raises(ValueError, match="saved before the units and naming batch"):
        export.export_xdmf(old, tmp_path / "old.xdmf")
    assert not (tmp_path / "old.xdmf").exists()
