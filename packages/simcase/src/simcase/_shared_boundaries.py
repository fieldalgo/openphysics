# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two boundary names of a document (sides, tags, selections) may hold the same mesh edges."""
import numpy as np

from .diagnostics import DocumentError


def edge_keys(edges):
    return {tuple(sorted(map(int, e))) for e in np.asarray(edges).reshape(-1, 2)}


def refuse_contradictions(edges_of, values, path):
    """Two names that share edges must give them the same value; otherwise the order of the names would decide silently. A single shared point
    (a corner) is left to the rule of the kind. ``values``: {name: value}; ``edges_of(name)``: node pairs; ``path``: of the key."""
    names = list(values)
    edges = {name: edge_keys(edges_of(name)) for name in names}
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            shared = edges[a] & edges[b]
            if shared and values[a] != values[b]:
                raise DocumentError(f"{path}.{b}: {b!r} and {a!r} share {len(shared)} edge(s) and give them different values; give the shared "
                                    "edges one value (or one name)", path=f"{path}.{b}", code="E-CONTRACT")
