# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A model reply read with its display meshes as arrays (cad_reply) gives the route the bytes the plain reading gives.

The replies are written here as the worker writes them (compact JSON, keys in the writer's order); no worker runs.
"""

import copy
import json
from decimal import Decimal

import numpy as np
import pytest

from simcase import reader
from simcase.studio import bodies, cad_replay, cad_reply


def body(k, n=4, dx=0.0):
    """A body of one face per two triangles of a strip of ``n`` squares, with awkward floats and a seam edge."""
    xs = [dx + i * 1.1 + 1e-13 * k for i in range(n + 1)]
    vertices = [[x, y, -0.0 if y else 4.733165431326071e-30] for x in xs for y in (0.0, 2.5)]
    triangles, owners = [], []
    for i in range(n):
        a, b, c, d = 2 * i, 2 * i + 1, 2 * i + 2, 2 * i + 3
        triangles += [[a, c, b], [b, c, d]]
        owners += [i % 2, i % 2]
    edges = [[vertices[0], vertices[1]], [vertices[0], vertices[2], vertices[4]], [vertices[3]]]
    table = [dict(area_mm2=1.0 + f, index=f, reference=f"r{k}/{f}" if f else None, sources=[f"s{k}/{f}"]) for f in range(2)]
    return dict(face_table=table, id=f"body{k}", import_=None,
                measure=dict(bbox=dict(max=[xs[-1], 2.5, 0.0], min=[xs[0], 0.0, 0.0]), faces=2),
                mesh=dict(edge_faces=[[0, 1], [0], [1]], edges_mm=edges, owners=owners, triangles=triangles,
                          vertices_mm=vertices), part="partdef1", voids=0)


def reply(n_bodies=3, **extra):
    bs = [body(k, n=3 + k, dx=10.0 * k) for k in range(n_bodies)]
    for b in bs:
        b["import"] = b.pop("import_")
    return dict(bodies=bs, kernel_commit="abc", ok=True, protocol=13, unresolved_sources=[], **extra)


def raw_of(r):
    return json.dumps(r, separators=(",", ":")).encode()


def route_bytes(raw, new):
    result = cad_reply.loads(raw) if new else None
    result = json.loads(raw) if result is None else result
    cad_replay._check_sources(result)
    result["display"] = cad_replay._display(result)
    return bodies.exact_json(result).body


@pytest.mark.parametrize("chunk", [cad_reply.CHUNK, 1, 7])
def test_the_arrays_are_the_numbers_of_the_plain_reading_to_the_bit(monkeypatch, chunk):
    monkeypatch.setattr(cad_reply, "CHUNK", chunk)
    raw = raw_of(reply())
    read, plain = cad_reply.loads(raw), json.loads(raw)
    assert read is not None
    for got, want in zip(read["bodies"], plain["bodies"]):
        mesh, lists = got.pop("mesh"), want.pop("mesh")
        assert isinstance(mesh, cad_reply.Mesh)
        vertices = np.asarray(lists["vertices_mm"], dtype=float).reshape(-1, 3)
        assert mesh["vertices"].dtype == np.float64 and np.array_equal(mesh["vertices"].view(np.int64), vertices.view(np.int64))
        assert np.array_equal(mesh["triangles"], np.asarray(lists["triangles"], dtype=np.int64).reshape(-1, 3))
        assert np.array_equal(mesh["owners"], np.asarray(lists["owners"], dtype=np.int64))
        assert mesh["edge_faces"] == lists["edge_faces"]
        assert [e.tolist() for e in mesh["edges"]] == lists["edges_mm"]
    assert read == plain                      # every other key and value as json.loads gives it


@pytest.mark.parametrize("chunk", [cad_reply.CHUNK, 5])
def test_the_route_writes_the_same_bytes(monkeypatch, chunk):
    monkeypatch.setattr(cad_reply, "CHUNK", chunk)
    raw = raw_of(reply())
    assert route_bytes(raw, new=True) == route_bytes(raw, new=False)


def _with(change):
    r = reply()
    change(r)
    return raw_of(r)


@pytest.mark.parametrize("name, raw", [
    ("no body mesh", raw_of(dict(ok=True, stage="sketch", bodies=[]))),
    ("a refusal", raw_of(dict(ok=False, code="CAD_WORKER", refused="x"))),
    ("another key in a mesh", _with(lambda r: r["bodies"][0]["mesh"].update(normals=[[0, 0, 1]]))),
    ("the keys in another order", _with(lambda r: r["bodies"][1].update(mesh=dict(reversed(list(r["bodies"][1]["mesh"].items())))))),
    ("rows of two", _with(lambda r: r["bodies"][0]["mesh"].update(vertices_mm=[v[:2] for v in r["bodies"][0]["mesh"]["vertices_mm"]]))),
    ("rows of six", _with(lambda r: r["bodies"][0]["mesh"].update(
        vertices_mm=[a + b for a, b in zip(r["bodies"][0]["mesh"]["vertices_mm"][::2], r["bodies"][0]["mesh"]["vertices_mm"][1::2])]))),
    ("ragged triangles", _with(lambda r: r["bodies"][2]["mesh"]["triangles"].__setitem__(0, [0, 1]))),
    ("empty owners", _with(lambda r: r["bodies"][0]["mesh"].update(owners=[], triangles=[]))),
    ("a point of two coordinates on an edge", _with(lambda r: r["bodies"][0]["mesh"]["edges_mm"][1].__setitem__(0, [1.0, 2.0]))),
    ("a mesh key outside a body", _with(lambda r: r.update(extra=dict(mesh=dict(a=1))))),
    ("whitespace", raw_of(reply()).replace(b'"owners":[', b'"owners": [')),
    ("an edge face that is not a number", _with(lambda r: r["bodies"][0]["mesh"]["edge_faces"].__setitem__(0, [0, "1"]))),
])
def test_any_other_reply_is_read_whole_as_before(name, raw):
    assert cad_reply.loads(raw) is None


def test_a_malformed_mesh_is_refused_as_before():
    # read whole, as before: the plain reading's refusal stands (a ragged array is a ValueError in _display)
    raw = _with(lambda r: r["bodies"][2]["mesh"]["triangles"].__setitem__(0, [0, 1]))
    assert cad_reply.loads(raw) is None
    with pytest.raises(ValueError):
        cad_replay._display(json.loads(raw))


def test_an_invalid_reply_is_none_and_json_refuses_it():
    raw = raw_of(reply())[:-40]
    assert cad_reply.loads(raw) is None
    with pytest.raises(ValueError):
        json.loads(raw)


@pytest.mark.parametrize("payload", [
    {"a": [1, 2.5, -0.0, 1e-300, 1.5e16, Decimal("1.10"), Decimal("2E-5"), True, None, "µ°\u2603\n\"\\"], "b": {}, "c": []},
    reply(),
    {"display": {"positions": "QUJD" * 1000}, "faces": [{"id": i, "names": [f"n{i}"]} for i in range(50)]},
])
def test_dumps_utf8_writes_the_bytes_of_dumps(payload):
    for options in (dict(separators=(",", ":"), ensure_ascii=False, allow_nan=False), dict(indent=2, sort_keys=True), {}):
        assert bytes(reader.dumps_utf8(copy.deepcopy(payload), **options)) == reader.dumps(payload, **options).encode("utf-8")


def test_dumps_utf8_refuses_as_dumps():
    for bad in ({"x": float("nan")}, {"x": {1, 2}}):
        with pytest.raises((ValueError, TypeError)) as want:
            reader.dumps(bad, allow_nan=False)
        with pytest.raises(want.type):
            reader.dumps_utf8(bad, allow_nan=False)
    with pytest.raises(UnicodeEncodeError):
        bodies.exact_json({"s": "\ud800"})


def _edited(edit):
    """A reply's bytes with ``edit`` (old, new) applied to the first body's mesh text, as a worker could write it."""
    raw = raw_of(reply())
    old, new = edit
    assert raw.count(old) >= 1
    return raw.replace(old, new, 1)


@pytest.mark.parametrize("edit", [
    (b'"vertices_mm":[[0.0,0.0,4.733165431326071e-30]', b'"vertices_mm":[[1e-300,1.5E+16,-2.5e-7]'),     # exponent forms
    (b'"vertices_mm":[[0.0,0.0,4.733165431326071e-30]', b'"vertices_mm":[[-0.0,0.0,-0.0]'),              # negative zero
    (b'"vertices_mm":[[0.0,0.0,4.733165431326071e-30]', b'"vertices_mm":[[3,0,7]'),                      # whole numbers written without a point
    (b'"vertices_mm":[[0.0,0.0,4.733165431326071e-30]', b'"vertices_mm":[[NaN,Infinity,-Infinity]'),     # what json.loads reads as nan and infinities
    (b'"triangles":[[0,2,1]', b'"triangles":[[0.0,2.0,1.0]'),              # integers written as floats
    (b'"owners":[0,', b'"owners":[0.0,'),
    (b'"edges_mm":[[[0.0,0.0,4.733165431326071e-30]', b'"edges_mm":[[[-0.0,1E-5,2]'),   # on an edge too
])
def test_numbers_of_every_form_are_read_as_json_loads_reads_them(edit):
    raw = _edited(edit)
    read, plain = cad_reply.loads(raw), json.loads(raw)
    assert read is not None
    mesh, lists = read["bodies"][0]["mesh"], plain["bodies"][0]["mesh"]
    want = np.asarray(lists["vertices_mm"], dtype=float).reshape(-1, 3)
    assert np.array_equal(mesh["vertices"].view(np.int64), want.view(np.int64))     # nan and -0.0 to the bit
    assert np.array_equal(mesh["triangles"], np.asarray(lists["triangles"], dtype=np.int64).reshape(-1, 3))
    assert np.array_equal(mesh["owners"], np.asarray(lists["owners"], dtype=np.int64))
    assert all(np.array_equal(a.view(np.int64), np.asarray(l, dtype=float).view(np.int64))
               for a, l in zip(mesh["edges"], lists["edges_mm"]))
    if b"NaN" not in raw:                     # exact_json refuses a nan, both ways alike
        assert route_bytes(raw, new=True) == route_bytes(raw, new=False)


def test_an_integer_too_large_for_int64_is_read_whole_as_before():
    raw = _edited((b'"triangles":[[0,2,1]', b'"triangles":[[1180591620717411303424,2,1]'))
    assert cad_reply.loads(raw) is None
    with pytest.raises(OverflowError):
        cad_replay._display(json.loads(raw))


def test_reading_a_reply_and_writing_the_route_s_reply_takes_a_few_times_the_reply():
    """A guard against the whole-reply Python lists coming back: the memory Python allocates while reading a reply
    of display meshes and writing the route's reply (tracemalloc, numpy's arrays included) is under 5 times the
    reply's bytes; it is 3.2 times with cad_reply, and 7.9 times when the meshes are read by json.loads."""
    import tracemalloc
    r = dict(bodies=[body(k, n=12000, dx=1e5 * k) for k in range(3)], kernel_commit="abc", ok=True, protocol=13,
             unresolved_sources=[])
    for b in r["bodies"]:
        b["import"] = b.pop("import_")
    box = [raw_of(r)]
    size = len(box[0])
    del r
    tracemalloc.start()
    try:
        raw = box.pop()
        result = cad_reply.loads(raw)
        del raw
        cad_replay._check_sources(result)
        result["display"] = cad_replay._display(result)
        reply_bytes = bodies.exact_json(result).body
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    assert reply_bytes and peak < 5 * size, (peak / size)
