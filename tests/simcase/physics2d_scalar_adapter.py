# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A test-only adapter of Studio's 2D physics page (check A, amendment A1.1): one scalar field on a structured mesh,
no flow names, its own values and boundary rows, no vector field. It runs through the server shell
(``physics2d_runs``) unchanged: the test adds it to ``ADAPTERS``.

Its document: ``{"physics": {"s": {"type": "test.scalar2d", "a": <number>, "cells": <int>, "sleep": <seconds>}}}``.
The field is f(x, y) = a x² + y on the unit square, nodal; the boundary rows give each side's mean of f.
"""
from __future__ import annotations

import time

import numpy as np

from simcase import DocumentError
from simcase.studio.physics2d_runs import b64

ID = "scalar-test"
TITLE = "A scalar test field"
TYPES = ("test.scalar2d",)
MAX_TRIANGLES = 5_000


class Doc:
    def __init__(self, entry):
        self.entry = entry


def read(doc):
    entry = next(iter(doc["physics"].values()))
    a = entry.get("a")
    try:                                   # Studio's request reader gives a decimal.Decimal for a number
        float(a)
        number = not isinstance(a, (str, bool))
    except (TypeError, ValueError):
        number = False
    if not number:
        raise DocumentError("physics.s.a: a is a number", code="E-VALUE-FORM", path="physics.s.a")
    cells = entry.get("cells", 4)
    if isinstance(cells, bool) or not float(cells).is_integer() or cells < 1:
        raise DocumentError("physics.s.cells: cells is a whole number above 0", code="E-DOMAIN", path="physics.s.cells")
    return Doc(entry)


def mesh(document):
    n = int(document.entry.get("cells", 4))
    g = np.linspace(0.0, 1.0, n + 1)
    x, y = np.meshgrid(g, g, indexing="xy")
    nodes = np.column_stack([x.ravel(), y.ravel()])
    tri = []
    for j in range(n):
        for i in range(n):
            a, b, c, d = j * (n + 1) + i, j * (n + 1) + i + 1, (j + 1) * (n + 1) + i + 1, (j + 1) * (n + 1) + i
            tri += [(a, b, c), (a, c, d)]
    sides = {"south": [(i, i + 1) for i in range(n)],
             "east": [(j * (n + 1) + n, (j + 1) * (n + 1) + n) for j in range(n)],
             "north": [((n + 1) * n + i + 1, (n + 1) * n + i) for i in range(n)],
             "west": [((j + 1) * (n + 1), j * (n + 1)) for j in range(n)]}
    return nodes, np.array(tri), sides


def triangles(meshed) -> int:
    return len(meshed[1])


def check_extra(document) -> dict:
    return {"cells": int(document.entry.get("cells", 4))}


class Result:
    def __init__(self, nodes, tri, sides, values, a):
        self.nodes, self.tri, self.sides, self.values, self.a = nodes, tri, sides, values, a


def solve(document, meshed):
    time.sleep(float(document.entry.get("sleep", 0)))
    nodes, tri, sides = meshed
    a = float(document.entry["a"])
    return Result(nodes, tri, sides, a * nodes[:, 0] ** 2 + nodes[:, 1], a)


def record(result) -> dict:
    v = result.values
    rows = [{"name": side, "mean": float(np.mean([(v[i] + v[j]) / 2 for i, j in pairs]))}
            for side, pairs in sorted(result.sides.items())]
    return {"mesh": {"nodes": b64(result.nodes, "f8"), "node_count": len(result.nodes),
                     "triangles": b64(result.tri, "u4"), "triangle_count": len(result.tri),
                     "boundary": {k: b64(np.array(p).reshape(-1, 2), "u4") for k, p in sorted(result.sides.items())},
                     "coordinates": ["x", "y"], "axisymmetric": False},
            "fields": [{"name": "f", "title": "f", "unit": "1", "where": "nodes", "values": b64(v, "f4")}],
            "default_field": "f", "vector": None,
            "values": [["a", result.a, None], ["Largest f", float(v.max()), "1"]],
            "boundary": {"columns": [{"key": "mean", "title": "mean of f", "unit": "1"}], "rows": rows, "depth": None},
            "balance": None, "history": None}
