# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the 2D physics page's topology and homogenization adapters share: reading, the mesh of the record, digests and
the warnings of a run. These kinds mesh inside ``simcase.run``: ``mesh`` counts the triangles before the solve, and
``solve`` is ``simcase.run`` itself."""
from __future__ import annotations

import hashlib

import numpy as np

from simcase import Document

from .magnetics2d_runs import warnings
from .physics2d_runs import b64


def read(doc: dict) -> Document:
    d = Document.from_dict(doc)
    d.validate()
    return d


def digests(result) -> dict:
    """{name: SHA-256} of every array of ``result.arrays()`` (C order, native float64 or int)."""
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(result.arrays().items())}


def estimated_triangles(document, copies=1) -> dict:
    """``{"estimated_triangles": 4 A / h^2}`` of the domain, or nothing without one element size."""
    size = (document.si.get("mesh") or {}).get("element_size")
    if not size:
        return {}
    d = next(iter(document.si["geometry"]["components"].values()))["domain"]
    area = (float(d["xmax"]) - float(d["xmin"])) * (float(d["ymax"]) - float(d["ymin"]))
    return {"estimated_triangles": int(round(copies * 4 * area / float(size) ** 2))}


def mesh_record(result) -> dict:
    """The record's mesh: its outline is the mesh's outer edges and holes, named by the boundary tags where it has them."""
    a = result.arrays()
    x, tris = a["node_coordinates"], a["triangles"]
    pairs = np.sort(np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]]), axis=1)
    edges, counts = np.unique(pairs, axis=0, return_counts=True)
    return {"nodes": b64(x, "f8"), "node_count": len(x), "triangles": b64(tris, "u4"), "triangle_count": len(tris),
            "boundary": {"outline": b64(edges[counts == 1], "u4")}, "coordinates": ["x", "y"], "axisymmetric": False}


def region_field(result) -> dict:
    """The regions as a labelled field: each triangle's value is its region's place in ``labels``."""
    a, names = result.arrays(), list(result.mesh.region_names)
    return {"name": "region", "title": "region", "unit": "", "where": "triangles",
            "values": b64(a["triangle_regions"], "f4"),
            "labels": [f"{n} ({result.region_materials[n]})" if result.region_materials[n] != n else n for n in names]}


def finish(record: dict, result) -> dict:
    """The record with the run's warnings, when there are any."""
    if found := warnings(result):
        record["warnings"] = found
    return record
