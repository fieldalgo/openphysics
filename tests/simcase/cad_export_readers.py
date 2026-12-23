# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent readers of the CAD stage 6c exports (cad_export_cases.json): Gmsh MSH 4.1 ASCII, VTK XML
unstructured grids (VTU) and ParaView collections (PVD), and the summary and sweep CSV tables.

They follow the formats' own specifications (Gmsh reference manual, MSH file format version 4.1; VTK
file formats, XML formats; RFC 4180) with the standard library and numpy only, and import nothing of the
writers they check (meshine, gmshio, meshio, simcase.export, Studio), so that an export read back here
and compared with its record bit for bit checks the writer and not a reader shared with it."""
import base64
import csv
import io
import struct
import xml.etree.ElementTree as ET
import zlib

import numpy as np

# ---- Gmsh MSH 4.1 (ASCII) --------------------------------------------------------------------------

NODES_PER_ELEMENT = {1: 2, 2: 3, 4: 4, 15: 1}  # line, triangle, tetrahedron, point


def _sections(text):
    """{name: [lines]} of the $Name ... $EndName sections (a name may repeat: lists in order)."""
    out, name, body = {}, None, None
    for line in text.splitlines():
        line = line.strip()
        if name is None:
            if line.startswith("$"):
                name, body = line[1:], []
            elif line:
                raise ValueError(f"text outside a section: {line!r}")
        elif line == f"$End{name}":
            out.setdefault(name, []).append(body)
            name = None
        else:
            body.append(line)
    if name is not None:
        raise ValueError(f"unterminated section ${name}")
    return out


def _quoted_name(rest):
    if not (rest.startswith('"') and rest.endswith('"')):
        raise ValueError(f"physical name not quoted: {rest!r}")
    return rest[1:-1]


def read_msh(text):
    """Parse an MSH 4.1 ASCII file: {"physical_names": {(dim, tag): name}, "entities": {(dim, tag):
    [physical tags]}, "nodes": {tag: (x, y, z) floats}, "elements": [(dim, entity, type, tag, (nodes...))]}."""
    sec = _sections(text)
    (fmt,) = sec["MeshFormat"]
    version, file_type, size = fmt[0].split()
    if version != "4.1" or file_type != "0":
        raise ValueError(f"not MSH 4.1 ASCII: {fmt[0]!r}")
    names = {}
    for body in sec.get("PhysicalNames", []):
        count = int(body[0])
        for line in body[1:1 + count]:
            dim, tag, rest = line.split(maxsplit=2)
            names[(int(dim), int(tag))] = _quoted_name(rest)
    entities = {}
    if "Entities" in sec:
        (body,) = sec["Entities"]
        counts = [int(x) for x in body[0].split()]
        lines = iter(body[1:])
        for dim, count in enumerate(counts):
            for _ in range(count):
                parts = next(lines).split()
                tag = int(parts[0])
                skip = 4 if dim == 0 else 7  # tag x y z | tag minX minY minZ maxX maxY maxZ
                n_phys = int(parts[skip])
                entities[(dim, tag)] = [int(x) for x in parts[skip + 1:skip + 1 + n_phys]]
    (body,) = sec["Nodes"]
    n_blocks, n_nodes = (int(x) for x in body[0].split()[:2])
    nodes, i = {}, 1
    for _ in range(n_blocks):
        dim, entity, parametric, count = (int(x) for x in body[i].split())
        if parametric:
            raise ValueError("parametric nodes are not read")
        tags = [int(body[i + 1 + k]) for k in range(count)]
        coords = [tuple(float(v) for v in body[i + 1 + count + k].split()) for k in range(count)]
        for t, c in zip(tags, coords):
            if len(c) != 3 or t in nodes:
                raise ValueError(f"bad node {t}")
            nodes[t] = c
        i += 1 + 2 * count
    if len(nodes) != n_nodes:
        raise ValueError("node count")
    (body,) = sec["Elements"]
    n_blocks, n_elements = (int(x) for x in body[0].split()[:2])
    elements, i = [], 1
    for _ in range(n_blocks):
        dim, entity, etype, count = (int(x) for x in body[i].split())
        width = NODES_PER_ELEMENT[etype]
        for k in range(count):
            parts = [int(x) for x in body[i + 1 + k].split()]
            if len(parts) != 1 + width:
                raise ValueError("element width")
            elements.append((dim, entity, etype, parts[0], tuple(parts[1:])))
        i += 1 + count
    if len(elements) != n_elements:
        raise ValueError("element count")
    return {"physical_names": names, "entities": entities, "nodes": nodes, "elements": elements}


def msh_mesh(parsed):
    """The mesh of a parsed MSH as the record holds it: nodes (N, 3) in node-tag order, tetrahedra (M, 4)
    as 0-based indices, the volume physical name of each tetrahedron, and {surface physical name: (K, 3)
    triangles} of 0-based indices."""
    order = sorted(parsed["nodes"])
    index = {t: k for k, t in enumerate(order)}
    nodes = np.array([parsed["nodes"][t] for t in order], dtype="<f8")
    names = parsed["physical_names"]

    def group_name(dim, entity):
        tags = parsed["entities"].get((dim, entity), [])
        found = [names[(dim, t)] for t in tags if (dim, t) in names]
        if len(found) != 1:
            raise ValueError(f"entity {(dim, entity)} has {len(found)} named physical groups")
        return found[0]

    tets, regions, faces = [], [], {}
    for dim, entity, etype, _, conn in parsed["elements"]:
        if etype == 4:
            tets.append([index[n] for n in conn])
            regions.append(group_name(3, entity))
        elif etype == 2:
            faces.setdefault(group_name(2, entity), []).append([index[n] for n in conn])
    return {"nodes": nodes, "tetrahedra": np.array(tets, dtype=np.int64), "regions": regions,
            "faces": {k: np.array(v, dtype=np.int64) for k, v in faces.items()}}


# ---- VTK XML (VTU, PVD) ----------------------------------------------------------------------------

VTK_TYPES = {"Int8": "i1", "UInt8": "u1", "Int16": "i2", "UInt16": "u2", "Int32": "i4", "UInt32": "u4",
             "Int64": "i8", "UInt64": "u8", "Float32": "f4", "Float64": "f8"}
#: nodes per cell of the VTK cell types read here (VTK file formats, cell types): line, triangle, tetrahedron,
#: quadratic edge and quadratic triangle (vertices, then the midpoints of the edges (0, 1), (1, 2), (2, 0))
VTK_WIDTHS = {3: 2, 5: 3, 10: 4, 21: 3, 22: 6}


def _decode_binary(text, dtype, header, compressed, endian):
    """An inline base64 DataArray: uncompressed, a header of one integer (the byte count) and the data;
    compressed (zlib), a header [blocks, block size, last block size, compressed sizes...] and the
    blocks. The header and the data may be encoded together or as two base64 runs (VTK writes the
    header apart when compressing); both are accepted, checked by the sizes."""
    hb = np.dtype(endian + VTK_TYPES[header]).itemsize
    raw_text = "".join(text.split())

    def parse(buf):
        if not compressed:
            (nbytes,) = struct.unpack(endian + {4: "I", 8: "Q"}[hb], buf[:hb])
            data = buf[hb:hb + nbytes]
            if len(data) != nbytes:
                raise ValueError("size")
            return data
        n, block, last = struct.unpack(endian + {4: "III", 8: "QQQ"}[hb], buf[:3 * hb])
        sizes = struct.unpack(endian + ({4: "I", 8: "Q"}[hb] * n), buf[3 * hb:(3 + n) * hb])
        pos, out = (3 + n) * hb, b""
        for s in sizes:
            out += zlib.decompress(buf[pos:pos + s])
            pos += s
        expected = ((n - 1) * block + (last if last else block)) if n else 0
        if len(out) != expected:
            raise ValueError("size")
        return out

    def split_runs():
        # header run first: its length in base64 characters follows from its byte count
        if not compressed:
            head_len = 4 * -(-hb // 3)
            head = base64.b64decode(raw_text[:head_len])
            return head + base64.b64decode(raw_text[head_len:])
        first = base64.b64decode(raw_text[:4 * -(-3 * hb // 3)])
        (n,) = struct.unpack(endian + {4: "I", 8: "Q"}[hb], first[:hb])
        head_len = 4 * -(-((3 + n) * hb) // 3)
        return base64.b64decode(raw_text[:head_len]) + base64.b64decode(raw_text[head_len:])

    for build in (lambda: base64.b64decode(raw_text), split_runs):
        try:
            data = parse(build())
            return np.frombuffer(data, dtype=endian + VTK_TYPES[dtype]).copy()
        except (ValueError, struct.error, zlib.error, base64.binascii.Error):
            continue
    raise ValueError("DataArray does not decode as VTK inline binary")


def read_vtu(text):
    """Parse a VTU file: {"points" (N, 3), "connectivity" (M, 4) for tetrahedra (else a list of each cell's
    nodes), "types", "blocks": [(type, (n, width) nodes)] of consecutive cells of one type, "point_data":
    {name: array}, "cell_data": {name: array}, "field_data": {name: array or str}, "attributes": the
    VTKFile attributes}. Cell types other than VTK_WIDTHS, or offsets that disagree with their widths, are
    refused."""
    root = ET.fromstring(text)
    if root.tag != "VTKFile" or root.get("type") != "UnstructuredGrid":
        raise ValueError("not a VTK UnstructuredGrid file")
    endian = "<" if root.get("byte_order", "LittleEndian") == "LittleEndian" else ">"
    header = root.get("header_type", "UInt32")
    compressed = root.get("compressor") == "vtkZLibDataCompressor"
    if root.get("compressor") not in (None, "vtkZLibDataCompressor"):
        raise ValueError(f"compressor {root.get('compressor')}")
    if root.find("AppendedData") is not None:
        raise ValueError("appended data is not read; the contract writes inline arrays")

    def array(el):
        dtype, fmt = el.get("type"), el.get("format", "ascii")
        comps = int(el.get("NumberOfComponents", "1"))
        if dtype == "String":
            return el.text or ""
        if fmt == "ascii":
            values = np.array((el.text or "").split(), dtype=endian + VTK_TYPES[dtype])
        elif fmt == "binary":
            values = _decode_binary(el.text or "", dtype, header, compressed, endian)
        else:
            raise ValueError(f"format {fmt}")
        return values.reshape(-1, comps) if comps > 1 else values

    grid = root.find("UnstructuredGrid")
    (piece,) = grid.findall("Piece")
    n_points, n_cells = int(piece.get("NumberOfPoints")), int(piece.get("NumberOfCells"))
    points = array(piece.find("Points/DataArray"))
    cells = {el.get("Name"): array(el) for el in piece.find("Cells").findall("DataArray")}
    offsets, types, conn = cells["offsets"], cells["types"], cells["connectivity"]
    if len(points) != n_points or len(types) != n_cells or len(offsets) != n_cells:
        raise ValueError("counts")
    starts = np.concatenate([[0], offsets[:-1]]).astype(np.int64)
    widths = offsets - starts
    unknown = sorted(set(types.tolist()) - set(VTK_WIDTHS))
    if unknown:
        raise ValueError(f"cell types {unknown} are not read")
    if n_cells and (not np.array_equal(widths, [VTK_WIDTHS[t] for t in types.tolist()]) or offsets[-1] != len(conn)):
        raise ValueError("offsets disagree with the cell types")
    out = {"points": points, "types": types, "attributes": dict(root.attrib),
           "point_data": {}, "cell_data": {}, "field_data": {}}
    if n_cells and np.all(types == 10) and np.all(widths == 4):
        out["connectivity"] = conn.reshape(-1, 4)
    else:
        out["connectivity"] = [conn[s:s + w] for s, w in zip(starts, widths)]
    blocks, begin = [], 0
    for k in range(1, n_cells + 1):
        if k == n_cells or types[k] != types[begin]:
            blocks.append((int(types[begin]), conn[starts[begin]:offsets[k - 1]].reshape(-1, VTK_WIDTHS[int(types[begin])])))
            begin = k
    out["blocks"] = blocks
    for tag, key in (("PointData", "point_data"), ("CellData", "cell_data")):
        node = piece.find(tag)
        if node is not None:
            for el in node.findall("DataArray"):
                out[key][el.get("Name")] = array(el)
    node = grid.find("FieldData")
    if node is not None:
        for el in node.findall("DataArray"):
            out["field_data"][el.get("Name")] = array(el)
    return out


def read_pvd(text):
    """A ParaView collection: [(timestep float, file name)] in file order."""
    root = ET.fromstring(text)
    if root.tag != "VTKFile" or root.get("type") != "Collection":
        raise ValueError("not a VTK Collection file")
    return [(float(ds.get("timestep")), ds.get("file")) for ds in root.find("Collection").findall("DataSet")]


# ---- CSV (RFC 4180, as contract version 12 section 10 writes it) -----------------------------------

def read_csv(data):
    """Rows of a CSV export given as bytes: UTF-8 without a byte order mark, comma separated, one header
    row, \\n line ends. Returns (header, rows) with every cell a string."""
    if data.startswith(b"\xef\xbb\xbf"):
        raise ValueError("byte order mark")
    if b"\r" in data:
        raise ValueError("line ends must be \\n")
    text = data.decode("utf-8")
    rows = list(csv.reader(io.StringIO(text, newline=""), delimiter=",", quotechar='"', strict=True))
    if not rows:
        raise ValueError("no header")
    width = len(rows[0])
    if any(len(r) != width for r in rows):
        raise ValueError("ragged rows")
    return rows[0], rows[1:]


def number(cell):
    """A numeric cell: the double it reads back to (an empty cell is None)."""
    return None if cell == "" else float(cell)


# ---- ECMAScript number and JSON text (contract version 12 section 10) ------------------------------

def js_number(x):
    """A double as ECMAScript's Number::toString writes it: the shortest digits that read back to the same
    double (Python's repr finds the same digits), placed by ECMA-262's rules: no fraction for an integer
    below 1e21, an exponent written as e+N or e-N without leading zeros, -0 written as 0."""
    x = float(x)
    if x != x:
        return "NaN"
    if x in (float("inf"), float("-inf")):
        return "Infinity" if x > 0 else "-Infinity"
    if x == 0:
        return "0"
    sign = "-" if x < 0 else ""
    mantissa, _, exp = repr(abs(x)).partition("e")
    whole, _, frac = mantissa.partition(".")
    digits = (whole + frac).lstrip("0")
    point = len(whole) + (int(exp) if exp else 0)  # decimal point position from the left of whole+frac
    point -= len(whole + frac) - len((whole + frac).lstrip("0"))
    digits = digits.rstrip("0")
    k, n = len(digits), point
    if k <= n <= 21:
        return sign + digits + "0" * (n - k)
    if 0 < n <= 21:
        return sign + digits[:n] + "." + digits[n:]
    if -6 < n <= 0:
        return sign + "0." + "0" * (-n) + digits
    e = n - 1
    exp_text = ("+" if e >= 0 else "-") + str(abs(e))
    return sign + digits[0] + ("." + digits[1:] if k > 1 else "") + "e" + exp_text


def js_json(value):
    """JSON.stringify's bytes for a JSON value read by Python's json module: no spaces, keys in their
    order, numbers by js_number (an int read from JSON is written as its digits), strings as JSON.stringify
    escapes them (quote, backslash and control characters; other characters as they are)."""
    if value is None:
        return "null"
    if value is True:
        return "true"
    if value is False:
        return "false"
    if isinstance(value, int):
        return js_number(float(value)) if abs(value) >= 2 ** 53 else str(value)
    if isinstance(value, float):
        return "null" if value != value or value in (float("inf"), float("-inf")) else js_number(value)
    if isinstance(value, str):
        out = ['"']
        short = {'"': '\\"', "\\": "\\\\", "\b": "\\b", "\f": "\\f", "\n": "\\n", "\r": "\\r", "\t": "\\t"}
        for ch in value:
            if ch in short:
                out.append(short[ch])
            elif ord(ch) < 0x20 or 0xD800 <= ord(ch) <= 0xDFFF:
                out.append(f"\\u{ord(ch):04x}")
            else:
                out.append(ch)
        return "".join(out) + '"'
    if isinstance(value, list):
        return "[" + ",".join(js_json(v) for v in value) + "]"
    if isinstance(value, dict):
        return "{" + ",".join(js_json(str(k)) + ":" + js_json(v) for k, v in value.items()) + "}"
    raise TypeError(type(value))
