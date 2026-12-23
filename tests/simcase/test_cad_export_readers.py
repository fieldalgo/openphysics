# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The independent export readers of the stage 6c corpus (cad_export_readers.py) read files written here
by hand from the formats' specifications, before they are used on Studio's exports."""
import base64
import struct
import sys
import zlib
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))
import cad_export_readers as X  # noqa: E402

COORDS = [(0.0, 0.0, 0.0), (0.001, 0.0, 0.0), (0.0, 0.002, 0.0), (0.0, 0.0, 0.0030000000000000001),
          (0.1 + 0.2, 1e-300, -2.5e-17)]
MSH = f"""$MeshFormat
4.1 0 8
$EndMeshFormat
$PhysicalNames
3
2 1 "body3/extrude2/sketch1/start"
2 2 "body3/extrude2/sketch1/side/left"
3 3 "body3"
$EndPhysicalNames
$Entities
0 0 2 1
1 0 0 0 0.003 0.002 0 1 1 0
2 0 0 0 0 0.002 0.003 1 2 0
7 0 0 0 0.3 0.002 0.003 1 3 2 1 2
$EndEntities
$Nodes
2 5 1 5
3 7 0 4
1
2
3
4
{' '.join(repr(c) for c in COORDS[0])}
{' '.join(repr(c) for c in COORDS[1])}
{' '.join(repr(c) for c in COORDS[2])}
{' '.join(repr(c) for c in COORDS[3])}
3 7 0 1
5
{' '.join(repr(c) for c in COORDS[4])}
$EndNodes
$Elements
3 4 1 4
2 1 2 1
1 1 2 3
2 2 2 1
2 1 3 4
3 7 4 2
3 1 2 3 4
4 2 3 4 5
$EndElements
"""


def test_msh_reads_nodes_elements_and_groups_exactly():
    parsed = X.read_msh(MSH)
    mesh = X.msh_mesh(parsed)
    assert mesh["nodes"].tobytes() == np.array(COORDS, dtype="<f8").tobytes()
    assert mesh["tetrahedra"].tolist() == [[0, 1, 2, 3], [1, 2, 3, 4]]
    assert mesh["regions"] == ["body3", "body3"]
    assert {k: v.tolist() for k, v in mesh["faces"].items()} == {
        "body3/extrude2/sketch1/start": [[0, 1, 2]], "body3/extrude2/sketch1/side/left": [[0, 2, 3]]}


@pytest.mark.parametrize("broken", [
    MSH.replace("4.1 0 8", "4.0 0 8"), MSH.replace("$EndNodes\n", ""), MSH.replace("3 1 2 3 4", "3 1 2 3"),
    MSH.replace('"body3"', "body3")])
def test_msh_refuses_what_it_does_not_read(broken):
    with pytest.raises((ValueError, KeyError, StopIteration)):
        X.msh_mesh(X.read_msh(broken))


POINTS = np.array(COORDS, dtype="<f8")
CONN = np.array([0, 1, 2, 3, 1, 2, 3, 4], dtype="<i8")
OFFS = np.array([4, 8], dtype="<i8")
TYPES = np.array([10, 10], dtype="u1")
TEMP = np.array([300.0, 300.5, 301.25, 1 / 3, 7e-310], dtype="<f8")
STRESS = np.array([[1.0, -2.0, 3.0], [4.5, 5.5, -6.5]], dtype="<f8")


def encode(array, header, compress):
    """VTK inline binary as the VTK file formats page describes it."""
    data = np.ascontiguousarray(array).tobytes()
    width = {"UInt32": "I", "UInt64": "Q"}[header]
    if not compress:
        return base64.b64encode(struct.pack("<" + width, len(data)) + data).decode()
    block = 16  # small blocks, so that several are used
    chunks = [data[i:i + block] for i in range(0, len(data), block)]
    packed = [zlib.compress(c) for c in chunks]
    head = struct.pack("<" + width * (3 + len(chunks)), len(chunks), block, len(chunks[-1]) % block,
                       *[len(p) for p in packed])
    return base64.b64encode(head).decode() + base64.b64encode(b"".join(packed)).decode()


def vtu(fmt, header="UInt32", compress=False):
    def da(name, arr, vtype, comps=1):
        if fmt == "ascii":
            body = " ".join(repr(float(v)) if vtype.startswith("Float") else str(int(v)) for v in np.ravel(arr))
        else:
            body = encode(arr, header, compress)
        extra = f' NumberOfComponents="{comps}"' if comps > 1 else ""
        return f'<DataArray type="{vtype}" Name="{name}"{extra} format="{fmt}">{body}</DataArray>'
    comp = ' compressor="vtkZLibDataCompressor"' if compress else ""
    return (f'<?xml version="1.0"?>\n<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" '
            f'header_type="{header}"{comp}><UnstructuredGrid><Piece NumberOfPoints="5" NumberOfCells="2">'
            f'<Points>{da("Points", POINTS, "Float64", 3)}</Points><Cells>{da("connectivity", CONN, "Int64")}'
            f'{da("offsets", OFFS, "Int64")}{da("types", TYPES, "UInt8")}</Cells>'
            f'<PointData>{da("temperature", TEMP, "Float64")}</PointData>'
            f'<CellData>{da("principal_stress", STRESS, "Float64", 3)}</CellData></Piece></UnstructuredGrid>'
            f'</VTKFile>')


@pytest.mark.parametrize("fmt,header,compress", [("ascii", "UInt32", False), ("binary", "UInt32", False),
                                                 ("binary", "UInt64", False), ("binary", "UInt32", True),
                                                 ("binary", "UInt64", True)])
def test_vtu_reads_every_inline_encoding_bit_for_bit(fmt, header, compress):
    got = X.read_vtu(vtu(fmt, header, compress))
    assert got["points"].tobytes() == POINTS.tobytes()
    assert got["connectivity"].tolist() == [[0, 1, 2, 3], [1, 2, 3, 4]]
    assert got["point_data"]["temperature"].tobytes() == TEMP.tobytes()
    assert got["cell_data"]["principal_stress"].tobytes() == STRESS.tobytes()


def _mixed(types, offsets, conn):
    """An ascii VTU of six points and the given cells (VTK XML formats)."""
    pts = " ".join(str(v) for v in [0, 0, 0, 1, 0, 0, 0, 1, 0, 0.5, 0, 0, 0.5, 0.5, 0, 0, 0.5, 0])
    return ('<?xml version="1.0"?>\n<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian">'
            f'<UnstructuredGrid><Piece NumberOfPoints="6" NumberOfCells="{len(types)}">'
            f'<Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">{pts}</DataArray></Points>'
            f'<Cells><DataArray type="Int64" Name="connectivity" format="ascii">{" ".join(map(str, conn))}</DataArray>'
            f'<DataArray type="Int64" Name="offsets" format="ascii">{" ".join(map(str, offsets))}</DataArray>'
            f'<DataArray type="UInt8" Name="types" format="ascii">{" ".join(map(str, types))}</DataArray></Cells>'
            '</Piece></UnstructuredGrid></VTKFile>')


def test_vtu_reads_quadratic_triangles_and_lines_in_blocks():
    got = X.read_vtu(_mixed([22, 3, 3], [6, 8, 10], [0, 1, 2, 3, 4, 5, 0, 1, 1, 2]))
    assert got["types"].tolist() == [22, 3, 3]
    assert [(t, b.tolist()) for t, b in got["blocks"]] == [(22, [[0, 1, 2, 3, 4, 5]]), (3, [[0, 1], [1, 2]])]
    with pytest.raises(ValueError, match="offsets disagree"):
        X.read_vtu(_mixed([22, 3], [3, 5], [0, 1, 2, 0, 1]))
    with pytest.raises(ValueError, match="not read"):
        X.read_vtu(_mixed([23], [8], [0, 1, 2, 3, 4, 5, 0, 1]))


def test_vtu_refuses_appended_data_and_other_compressors():
    with pytest.raises(ValueError):
        X.read_vtu(vtu("binary").replace("</UnstructuredGrid>", '</UnstructuredGrid><AppendedData encoding="raw">'
                                                                 '_</AppendedData>'))
    with pytest.raises(ValueError):
        X.read_vtu(vtu("binary", compress=True).replace("vtkZLibDataCompressor", "vtkLZ4DataCompressor"))


def test_pvd_lists_times_and_files():
    text = ('<?xml version="1.0"?><VTKFile type="Collection" version="0.1"><Collection>'
            '<DataSet timestep="0.0125" part="0" file="run_0.vtu"/><DataSet timestep="1.25" file="run_1.vtu"/>'
            '</Collection></VTKFile>')
    assert X.read_pvd(text) == [(0.0125, "run_0.vtu"), (1.25, "run_1.vtu")]


def test_csv_reads_rfc_4180_and_refuses_other_forms():
    data = 'name,value\nconditions_w/bc5,-100\n"a,b/""q""",1e-05\nresistance_ohm,\n'.encode()
    header, rows = X.read_csv(data)
    assert header == ["name", "value"]
    assert rows == [["conditions_w/bc5", "-100"], ['a,b/"q"', "1e-05"], ["resistance_ohm", ""]]
    assert X.number(rows[1][1]) == 1e-5 and X.number(rows[2][1]) is None
    for bad in (b"\xef\xbb\xbf" + data, data.replace(b"\n", b"\r\n"), b"a,b\n1\n"):
        with pytest.raises(ValueError):
            X.read_csv(bad)


@pytest.mark.parametrize("x,text", [
    (100.0, "100"), (0.1, "0.1"), (1e-7, "1e-7"), (1.5e21, "1.5e+21"), (1e21, "1e+21"), (-0.0, "0"),
    (123456789012345680000.0, "123456789012345680000"), (0.000001, "0.000001"), (1e-6 / 10, "1e-7"),
    (-2.5, "-2.5"), (5e-324, "5e-324"), (1.7976931348623157e308, "1.7976931348623157e+308"),
    (25.000000000000036, "25.000000000000036"), (0.30000000000000004, "0.30000000000000004"),
    (1234.5, "1234.5"), (1e20, "100000000000000000000"), (12e-7, "0.0000012")])
def test_js_number_follows_ecmascript(x, text):
    assert X.js_number(x) == text
    assert float(text) == x or (x == 0 and text == "0")


def test_js_json_matches_json_stringify_on_a_document():
    value = {"format": "openphysics-cad", "version": 12, "depth": 5.0, "x": 0.1, "tiny": 1e-7, "neg": -0.0,
             "s": 'a"b\\c\n\u0001é', "list": [1, 2.5, None, True, False, {}], "big": 1e21}
    assert X.js_json(value) == ('{"format":"openphysics-cad","version":12,"depth":5,"x":0.1,"tiny":1e-7,'
                                '"neg":0,"s":"a\\"b\\\\c\\n\\u0001é","list":[1,2.5,null,true,false,{}],"big":1e+21}')
