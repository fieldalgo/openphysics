# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two boundary tags of a 2D mesh may hold the same edge: a side, and a selection on it. A load given under both would be applied twice."""
import numpy as np


def edge_keys(edges):
    """The edges as a set of sorted node pairs."""
    return {(min(a, b), max(a, b)) for a, b in np.asarray(edges, dtype=int).reshape(-1, 2).tolist()}


def refuse_shared_edges(edges_of, name, tags, others=(), why="it would be applied twice there"):
    """Raise ValueError when two of ``tags``, all given data in the argument ``name``, hold one mesh edge.

    ``edges_of``: tag -> (E, 2) node pairs. ``others``: (argument name, tags) of data that cannot stand on an edge of ``tags`` either;
    a tag that is in both is left to the caller, whose rules for one tag may differ."""
    held = {}
    for tag in tags:
        for key in sorted(edge_keys(edges_of(tag))):
            first = held.setdefault(key, tag)
            if first != tag:
                count = len(edge_keys(edges_of(first)) & edge_keys(edges_of(tag)))
                raise ValueError(f"{name}: tags {first!r} and {tag!r} share {count} mesh edge{'s' * (count > 1)}, such as the one of nodes {key}; "
                                 f"{why}. Give each edge one entry")
    for other_name, other_tags in others:
        for other in other_tags:
            if other in tags:
                continue
            shared = sorted(edge_keys(edges_of(other)) & held.keys())
            if shared:
                raise ValueError(f"{name} tag {held[shared[0]]!r} and {other_name} tag {other!r} share {len(shared)} mesh "
                                 f"edge{'s' * (len(shared) > 1)}, such as the one of nodes {shared[0]}. Give each edge one condition")


def refuse_dropped(edges_of, name, tags, other_name, others):
    """Raise ValueError when data of the argument ``name`` lie on an edge where ``other_name`` prescribes the solution: they would have no effect."""
    others = {other: edge_keys(edges_of(other)) for other in others}
    for tag in tags:
        own = edge_keys(edges_of(tag))
        for other, edges in others.items():
            shared = sorted(own & edges)
            if shared:
                raise ValueError(f"{name} tag {tag!r} and {other_name} tag {other!r} share {len(shared)} mesh edge{'s' * (len(shared) > 1)}, such as the "
                                 f"one of nodes {shared[0]}; the {name} would have no effect there. Give each edge one condition")
