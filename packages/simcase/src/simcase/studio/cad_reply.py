# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A model reply of the CAD worker read with each body's display mesh as arrays.

A rebuild's reply is almost all display meshes: of the 376 MiB reply of 24 instances of NIST CTC-02, 370 MiB are the
bodies' ``mesh`` objects. ``json.loads`` makes a Python list, float or int of every number in them, about seven times
the reply's bytes. ``loads`` reads the same reply with each ``mesh`` object's arrays parsed by ``json`` a few MiB at a
time and kept as numpy arrays, so the numbers are the ones ``json.loads`` gives, to the bit.

An assembly's reply (protocol 11, cad_document_v17.md section 12) holds each part definition body's mesh once, in
``meshes`` entries ``{"body", "mesh", "part"}``, and its bodies name theirs (``mesh_of``, ``motion``); those ``mesh``
objects are read the same way.

It reads only a reply of exactly the form the worker writes: each ``mesh`` an object of the five keys
``edge_faces``, ``edges_mm``, ``owners``, ``triangles``, ``vertices_mm`` in that order, of the shapes ``_display``
reads. For any other reply it returns None, and the caller reads it with ``json.loads`` as before, so every refusal is
the one it was.
"""

from __future__ import annotations

import json

import numpy as np

#: the keys of a display mesh, in the order the worker writes them
KEYS = (b"edge_faces", b"edges_mm", b"owners", b"triangles", b"vertices_mm")
#: the bytes of one array read at a time
CHUNK = 1 << 22


class Unexpected(Exception):
    """A reply that is not of the form ``loads`` reads: the caller reads it whole."""


class Mesh(dict):
    """A display mesh read by ``loads``: ``edge_faces`` (lists), ``edges`` ((k, 3) float arrays, one per edge),
    ``owners`` (int64), ``triangles`` ((n, 3) int64) and ``vertices`` ((m, 3) float, mm)."""


def _pieces(inner, separator, chunk=CHUNK):
    """``inner``, an array's text without its brackets, cut about every ``chunk`` bytes after a ``separator``:
    ``],[`` between rows (the ``]`` stays with its row) or ``,`` between numbers."""
    start, n = 0, len(inner)
    rows = separator == b"],["
    while start < n:
        cut = inner.find(separator, start + chunk) if start + chunk < n else -1
        if cut < 0:
            yield inner[start:]
            return
        yield inner[start:cut + 1 if rows else cut]
        start = cut + (2 if rows else 1)


def _array(text, dtype, width=None):
    """``np.asarray(json.loads(text), dtype)``, read a piece at a time; Unexpected unless it is 2-D of ``width``
    columns (with ``width`` None, 1-D)."""
    if not (text.startswith(b"[") and text.endswith(b"]")):
        raise Unexpected
    inner = text[1:-1]
    if not inner:
        raise Unexpected                    # an empty array: the plain reading gives its shape
    parts = []
    for piece in _pieces(inner, b"],[" if width else b","):
        part = np.asarray(json.loads(b"[" + piece + b"]"), dtype=dtype)
        if part.ndim != (2 if width else 1) or (width and part.shape[1] != width):
            raise Unexpected
        parts.append(part)
    return np.concatenate(parts)


def _mesh(span):
    """The display mesh object ``span`` (its bytes, braces included) as a ``Mesh``."""
    values, at = {}, 1
    for i, key in enumerate(KEYS):
        head = b'"' + key + b'":'
        if span[at:at + len(head)] != head:
            raise Unexpected
        at += len(head)
        if i + 1 < len(KEYS):
            end = span.find(b',"' + KEYS[i + 1] + b'":', at)
            if end < 0:
                raise Unexpected
        else:
            end = len(span) - 1
        values[key], at = span[at:end], end + 1
    edge_faces = json.loads(values[b"edge_faces"])
    edges = []
    for line in json.loads(values[b"edges_mm"]):
        points = np.asarray(line, dtype=float)
        if points.ndim != 2 or points.shape[1] != 3:
            raise Unexpected
        edges.append(points)
    if not isinstance(edge_faces, list) or not all(
            isinstance(pair, list) and all(isinstance(f, int) and not isinstance(f, bool) for f in pair)
            for pair in edge_faces):
        raise Unexpected
    return Mesh(edge_faces=edge_faces, edges=edges, owners=_array(values[b"owners"], np.int64),
                triangles=_array(values[b"triangles"], np.int64, 3), vertices=_array(values[b"vertices_mm"], float, 3))


def loads(raw):
    """``json.loads(raw)`` of a model reply with each ``mesh`` a ``Mesh``: each body's, or each ``meshes`` entry's in an
    assembly's reply; None where ``raw`` is not a reply of that form (no mesh, a mesh of other keys or shapes, a
    ``mesh`` key anywhere else)."""
    if not isinstance(raw, (bytes, bytearray)):
        return None
    spans, pieces, at = [], [], 0
    while True:
        i = raw.find(b'"mesh":{', at)
        if i < 0:
            break
        j = raw.find(b"}", i)                 # a display mesh holds no object, so its own brace ends it
        if j < 0:
            return None
        pieces += [raw[at:i], b'"mesh":%d' % len(spans)]
        spans.append((i + 7, j + 1))
        at = j + 1
    if not spans:
        return None
    pieces.append(raw[at:])
    try:
        result = json.loads(b"".join(pieces))
    except ValueError:
        return None
    del pieces
    bodies = result.get("bodies") if isinstance(result, dict) else None
    holders = result.get("meshes") if isinstance(result, dict) and "meshes" in result else bodies
    if not isinstance(bodies, list) or not isinstance(holders, list) or len(holders) != len(spans) or not all(
            isinstance(holder, dict) and type(holder.get("mesh")) is int and holder["mesh"] == k
            for k, holder in enumerate(holders)):
        return None
    if holders is not bodies and any(not isinstance(body, dict) or "mesh" in body for body in bodies):
        return None
    try:
        for holder, (start, end) in zip(holders, spans):
            holder["mesh"] = _mesh(raw[start:end])
    except (Unexpected, ValueError, TypeError, OverflowError):
        return None
    return result
