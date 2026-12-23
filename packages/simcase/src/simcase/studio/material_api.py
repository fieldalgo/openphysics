# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A periodic cell's result as a material of the open document: ``POST /api/model3d/material/files`` and
``POST /api/model3d/material/add``.

Both call what ``simcase material`` calls (``simcase.effective_material``), so the entry and every refusal are the command
line's; a refusal names "the result" where the command line names the folder. Nothing is written to disk: the page adds the
returned document as an edit, and the user saves it.

- ``files`` takes a results folder's two files in one body: a line ``{"summary_bytes": n}``, the n bytes of
  ``summary.json``, then ``fields.npz``. The answer is ``{material, text, physics_type, deviation, expansion_deviation,
  omitted}``; ``text`` is the entry as the command line prints it. The archive is untrusted: ``archive_refusal`` bounds its
  directory before it is opened, and only the tensors are unpacked (``effective_material._small_array``).
- ``add`` takes ``{doc, name, material}`` and answers ``{doc, omitted}``: the document with the material added, and why a
  conductivity of three values was left out of it, or null; a name in use is refused and nothing changes.
"""
from __future__ import annotations

import io
import json
import struct

from fastapi import APIRouter, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import JSONResponse

from simcase.effective_material import HomogenizedMaterialError, add_material, material_of_files

from .bodies import RequestRefused, exact_json, read_envelope

router = APIRouter()
NO_STORE = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}
#: the largest cell the engine takes (110,000 unknowns, about 200,000 tetrahedra) saves about 85 MB
FILES_BYTES = 128 * 2 ** 20
SUMMARY_BYTES = 4 * 2 ** 20
HEADER_BYTES = 64
#: the arrays a homogenization result saves (a 2D one is refused in the command line's words)
ARRAYS = frozenset({"node_coordinates", "tetrahedra", "tetrahedron_regions", "elasticity_tensor", "displacement", "stress",
                    "linear_expansion_coefficient", "free_expansion_displacement", "free_expansion_stress",
                    "thermal_conductivity", "temperature", "heat_flux", "triangles", "triangle_regions", "result_format",
                    "field_layout", "metadata_json"})
TOO_LARGE = f"The two files of a result are at most {FILES_BYTES // 2 ** 20} MB together."
NOT_FRAMED = "The request is a line {\"summary_bytes\": n}, then summary.json and fields.npz."
FOREIGN = "fields.npz is not the file of a homogenization result: {why}."
#: a zip archive's last record, without a comment, as numpy writes it
_END = struct.Struct("<4s4H2LH")
_ENTRY = struct.Struct("<4s6H3L5H2L")


def archive_refusal(data) -> str | None:
    """Why ``data`` (a memoryview) is no ``fields.npz`` of a cell, or None. Reads the archive's directory only, with its size
    bounded, before ``zipfile`` builds an object per entry."""
    if len(data) < _END.size:
        return "it is empty or cut"
    mark, disk, start_disk, here, count, size, offset, comment = _END.unpack_from(data, len(data) - _END.size)
    if mark != b"PK\5\6" or disk or start_disk or comment or here != count:
        return "it is cut or no zip archive"
    if len(data) >= _END.size + 20 and bytes(data[-_END.size - 20:-_END.size - 16]) == b"PK\6\7":
        return "its directory is of another format"
    if count > len(ARRAYS) or size > 65536 or offset + size != len(data) - _END.size:
        return "its directory has other entries"
    names, at = [], offset
    for _ in range(count):
        if at + _ENTRY.size > offset + size:
            return "its directory is damaged"
        entry = _ENTRY.unpack_from(data, at)
        if entry[0] != b"PK\1\2":
            return "its directory is damaged"
        name = bytes(data[at + _ENTRY.size:at + _ENTRY.size + entry[10]])
        names.append(name)
        at += _ENTRY.size + entry[10] + entry[11] + entry[12]
    other = [n for n in names if n not in {f"{a}.npy".encode() for a in ARRAYS}]
    if other or len(set(names)) != len(names):
        return "it holds other arrays"
    return None


def answer(found) -> dict:
    """What the page is told of a ``HomogenizedMaterial``."""
    return {"material": found.material, "text": json.dumps(found.material, indent=2, ensure_ascii=False),
            "physics_type": found.physics_type, "deviation": found.deviation,
            "expansion_deviation": found.expansion_deviation, "omitted": found.omitted}


def refused(message, status=400):
    return JSONResponse({"detail": message}, status_code=status, headers=NO_STORE)


def from_files(raw: bytes) -> dict:
    """The answer of ``files``; ``HomogenizedMaterialError`` with the words of a refusal."""
    head = raw[:HEADER_BYTES].split(b"\n", 1)
    try:
        header = json.loads(head[0]) if len(head) == 2 else None
        size = header["summary_bytes"] if set(header) == {"summary_bytes"} else None
    except (ValueError, TypeError, KeyError, RecursionError):
        size = None
    start = len(head[0]) + 1
    if type(size) is not int or not 0 <= size <= min(SUMMARY_BYTES, len(raw) - start):
        raise HomogenizedMaterialError(NOT_FRAMED)
    view = memoryview(raw)
    fields = view[start + size:]
    why = archive_refusal(fields)
    # a cut or empty archive is said in the command line's words; a foreign one is not opened at all
    if why is not None and not why.startswith("it is"):
        raise HomogenizedMaterialError(FOREIGN.format(why=why))
    return answer(material_of_files(bytes(view[start:start + size]), io.BytesIO(b"" if why else fields)))


@router.post("/api/model3d/material/files")
async def material_files(request: Request):
    declared = (request.headers.get("content-length") or "").strip()
    if declared.isascii() and declared.isdigit() and int(declared) > FILES_BYTES:
        return refused(TOO_LARGE, 413)
    raw = bytearray()
    async for chunk in request.stream():
        if len(raw) + len(chunk) > FILES_BYTES:
            return refused(TOO_LARGE, 413)
        raw.extend(chunk)
    try:
        return JSONResponse(await run_in_threadpool(from_files, raw), headers=NO_STORE)
    except HomogenizedMaterialError as exc:
        return refused(str(exc))


@router.post("/api/model3d/material/add")
async def material_add(request: Request):
    try:
        tree, found = read_envelope(await request.body(), optional=("name", "material"))
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return refused("; ".join(d.message for d in found))
    name, material = tree.get("name"), tree.get("material")
    if not isinstance(name, str) or not isinstance(material, dict):
        return refused("the request body gives the material's name and the material")
    try:
        doc, omitted = add_material(tree["doc"], name, material)
        return exact_json({"doc": doc, "omitted": omitted})
    except HomogenizedMaterialError as exc:
        return refused(str(exc))


def install(app) -> None:
    for route in router.routes:
        app.add_api_route(route.path, route.endpoint, methods=list(route.methods), include_in_schema=False)
