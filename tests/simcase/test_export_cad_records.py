# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Export of Studio CAD run records: VTU (simcase.export.export_cad_record and
export_cad_time_series, with meshio) and Gmsh MSH 4.1 (write_cad_msh, with meshine.write_msh).

The records (data/cad_records_small.json) are small runs of the version 10 and 11 studies,
transient heat, electric conduction (one with an insulating body bonded to a conductor), structural
and thermo-structural (one transient, one with a separated pair), saved by the server's solve. The VTU is
read back with meshio and its FieldData with xml.etree; the MSH is read back with gmshio.read_msh, an
independent reader: every array comes back exactly as the record holds it.
"""
import base64
import json
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest

from simcase import export

RECORDS = json.loads((Path(__file__).parent / "data" / "cad_records_small.json").read_text())
meshio = pytest.importorskip("meshio")


def unpack(text, dtype, width=None):
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


def mesh_of(record):
    f = record["field"]
    return (unpack(f["nodes_m"], "<f8", 3), unpack(f["tetrahedra"], "<u4", 4).astype(np.int64),
            unpack(f["regions"], "<u4").astype(np.int64))


@pytest.mark.parametrize("name", sorted(RECORDS))
def test_a_record_exports_to_vtu_exactly(tmp_path, name):
    record = RECORDS[name]
    f = record["field"]
    saved = isinstance(f.get("temperature_k"), list)              # a record with saved times: its last one
    out = export.export_cad_record(record, tmp_path / "run.vtu", **({"time_index": len(f["temperature_k"]) - 1}
                                                                   if saved else {}))
    got = meshio.read(out)
    nodes, tets, regions = mesh_of(record)
    assert np.array_equal(got.points, nodes) and np.array_equal(got.cells_dict["tetra"], tets)
    assert np.array_equal(got.cell_data["regions"][0], regions)
    expected_point = {"temperature_k": "temperature", "potential_v": "electric_potential",
                      "displacement_m": "displacement"}
    for key, array in expected_point.items():
        if key not in f:
            assert array not in got.point_data
            continue
        value = f[key][-1] if isinstance(f[key], list) else f[key]
        want = unpack(value, "<f8", 3 if key == "displacement_m" else None)
        assert np.array_equal(got.point_data[array], want, equal_nan=True), array
    for key, array in {"current_density_a_m2": "current_density", "von_mises_pa": "von_mises_stress"}.items():
        if key in f:
            want = unpack(f[key], "<f8", 3 if key == "current_density_a_m2" else None)
            assert np.array_equal(got.cell_data[array][0], want), array
    if "principal_stress_pa" in f:
        principal = unpack(f["principal_stress_pa"], "<f8", 3)
        for k in range(3):
            assert np.array_equal(got.cell_data[f"principal_stress_{k + 1}"][0], principal[:, k])
        assert "largest first" in export.read_field_data(out)["conventions"]["order"]["principal_stress"]
    units = export.read_field_data(out)["units"]
    assert "regions" not in units
    assert {k: units[k] for k in units} == {
        k: v for k, v in {"temperature": "K", "electric_potential": "V", "displacement": "m",
                          "current_density": "A/m^2", "von_mises_stress": "Pa",
                          "principal_stress_1": "Pa", "principal_stress_2": "Pa",
                          "principal_stress_3": "Pa"}.items()
        if k in got.point_data or k in got.cell_data}


def test_an_insulator_keeps_its_nan_potential(tmp_path):
    out = export.export_cad_record(RECORDS["joule_insulating_bonded"], tmp_path / "run.vtu")
    potential = meshio.read(out).point_data["electric_potential"]
    assert np.isnan(potential).sum() == 14 and np.isfinite(potential).sum() == len(potential) - 14


def test_a_transient_record_exports_each_saved_time(tmp_path):
    record = RECORDS["transient_heat"]
    f = record["field"]
    first = export.export_cad_record(record, tmp_path / "first.vtu", time_index=0)
    assert np.array_equal(meshio.read(first).point_data["temperature"], unpack(f["temperature_k"][0], "<f8"))
    pvd = export.export_cad_time_series(record, tmp_path / "series", name="heat")
    sets = list(ET.parse(pvd).getroot().iter("DataSet"))
    assert [float(d.get("timestep")) for d in sets] == f["saved_s"]
    for k, d in enumerate(sets):
        got = meshio.read(pvd.parent / d.get("file"))
        assert np.array_equal(got.point_data["temperature"], unpack(f["temperature_k"][k], "<f8"))
        assert export.read_field_data(pvd.parent / d.get("file"))["units"] == {"temperature": "K"}


def test_a_steady_record_has_no_time_series(tmp_path):
    with pytest.raises(ValueError, match="no saved times"):
        export.export_cad_time_series(RECORDS["electric"], tmp_path / "series")


@pytest.mark.parametrize("name", sorted(RECORDS))
def test_a_record_mesh_writes_msh_that_gmshio_reads_back(tmp_path, name):
    gmshio = pytest.importorskip("gmshio")
    record = RECORDS[name]
    path = export.write_cad_msh(record, tmp_path / "mesh.msh")
    got = gmshio.read_msh(path)
    nodes, tets, regions = mesh_of(record)
    assert np.array_equal(got.points, nodes)
    # MSH keeps one element block per volume entity, so the tetrahedra come back grouped by body,
    # each body's in the record's order
    order = np.argsort(regions, kind="stable")
    assert np.array_equal(got.cells("tetra"), tets[order])
    names = record["field"]["region_names"]
    by_tet = [got.physical_names[(3, t)] for t in got.physical_tags("tetra")]
    assert by_tet == [names[r] for r in regions[order]]
    faces = record["field"]["boundary_faces"]
    for tag, tri in faces.items():
        assert np.array_equal(np.sort(got.cells_in(tag, "triangle"), axis=1),
                              np.sort(unpack(tri, "<u4", 3).astype(np.int64), axis=1)), tag


def test_refusals(tmp_path):
    record = RECORDS["electric"]
    with pytest.raises(ValueError, match="CAD run record"):
        export.export_cad_record({"result": "thermal2d"}, tmp_path / "x.vtu")
    with pytest.raises(ValueError, match=r"\.vtu"):
        export.export_cad_record(record, tmp_path / "x.vtk")
    with pytest.raises(ValueError, match=r"\.msh"):
        export.write_cad_msh(record, tmp_path / "x.txt")
    (tmp_path / "taken.vtu").write_text("")
    (tmp_path / "taken.msh").write_text("")
    with pytest.raises(FileExistsError):
        export.export_cad_record(record, tmp_path / "taken.vtu")
    with pytest.raises(FileExistsError):
        export.write_cad_msh(record, tmp_path / "taken.msh")
    with pytest.raises(export.Refused) as refused:      # cad_document_v12.md section 10: CAD_SCHEMA /time_index
        export.export_cad_record(RECORDS["transient_heat"], tmp_path / "y.vtu", time_index=99)
    assert (refused.value.code, refused.value.params) == ("CAD_SCHEMA", {"path": "/time_index"})


@pytest.mark.parametrize("name,index", [("transient_heat", -1), ("transient_heat", 3), ("transient_heat", True),
                                        ("transient_heat", "0"), ("transient_heat", 1.0), ("electric", 0),
                                        ("electric", -2)])
def test_a_time_index_outside_the_records_range_is_refused(tmp_path, name, index):
    """With saved times, 0 to their number - 1 (no negative index); without, only -1 (section 10)."""
    with pytest.raises(export.Refused) as refused:
        export.export_cad_record(RECORDS[name], tmp_path / "x.vtu", time_index=index)
    assert (refused.value.code, refused.value.params) == ("CAD_SCHEMA", {"path": "/time_index"})
    assert not (tmp_path / "x.vtu").exists()


def test_a_record_without_saved_times_takes_minus_one_or_none(tmp_path):
    a = export.export_cad_record(RECORDS["electric"], tmp_path / "a.vtu").read_bytes()
    assert export.export_cad_record(RECORDS["electric"], tmp_path / "b.vtu", time_index=-1).read_bytes() == a


def test_a_record_with_saved_times_and_no_index_writes_the_series_as_one_zip(tmp_path):
    import io
    import zipfile
    record = RECORDS["transient_heat"]
    with pytest.raises(ValueError, match=r"\.zip"):
        export.export_cad_record(record, tmp_path / "series.vtu")
    out = export.export_cad_record(record, tmp_path / "series.zip")
    times = record["field"]["saved_s"]
    with zipfile.ZipFile(io.BytesIO(out.read_bytes())) as z:
        names = z.namelist()
        assert names == [f"fields_{k}.vtu" for k in range(len(times))] + ["fields.pvd"]
        for k in range(len(times)):                       # each frame is the VTU of its time
            one = export.export_cad_record(record, tmp_path / f"one_{k}.vtu", time_index=k).read_bytes()
            assert z.read(f"fields_{k}.vtu") == one
        import xml.etree.ElementTree as ET
        sets = ET.fromstring(z.read("fields.pvd")).find("Collection")
        assert [(d.get("timestep"), d.get("file")) for d in sets] == \
            [(repr(float(t)), f"fields_{k}.vtu") for k, t in enumerate(times)]
    assert export.export_cad_record(record, tmp_path / "again.zip").read_bytes() == out.read_bytes()


def test_the_zip_holds_the_files_of_export_cad_time_series(tmp_path):
    """Unzipped, the series ZIP is export_cad_time_series's directory with name fields, byte for byte."""
    import io
    import zipfile
    record = RECORDS["transient_heat"]
    pvd = export.export_cad_time_series(record, tmp_path / "series")
    files = {p.name: p.read_bytes() for p in pvd.parent.iterdir()}
    assert sorted(files) == sorted([f"fields_{k}.vtu" for k in range(len(record["field"]["saved_s"]))] + ["fields.pvd"])
    out = export.export_cad_record(record, tmp_path / "series.zip")
    with zipfile.ZipFile(io.BytesIO(out.read_bytes())) as z:
        assert {n: z.read(n) for n in z.namelist()} == files
