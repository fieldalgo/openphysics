# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The size of a factorization in memory, before it is made: Studio's bound for the kinds that factor a 3D solid.

``galerkin._pencil3d.factorize`` factors in the reverse Cuthill-McKee order, whose factor fills the profile: every
entry of a row from its first nonzero to the diagonal. The profile is counted from the mesh in milliseconds. It tells a
slender bar from a cube, which a count of nodes does not: a cube reaches the same memory with 0.4 times the nodes.

Measured on ``mechanics.prestressed_modes3d`` (x86-64, one thread, 2026-12-23), bars of 10 x 10 x 200 mm to cubes, both
element orders, 1.3e6 to 4.6e7 entries: 61 to 104 bytes of peak memory an entry above 3e6 entries, on top of 0.2 GB. At
the bound the longest of them took 163 s (100 modes). A kind with another matrix gives its own constants, and a kind whose
runs hold many solves also a time: factoring takes a time that grows with the squares of the profile's rows.
"""

from __future__ import annotations

import numpy as np

#: the peak memory of a solve that Studio starts, bytes
MAXIMUM_MEMORY = 4e9
#: the longest solve that Studio starts, seconds, of a kind that estimates its time
MAXIMUM_SECONDS = 300.0
#: peak bytes an entry of the profile (real symmetric; both factors and the growth of their arrays) and without any
BYTES_PER_ENTRY = 110.0
BASE_MEMORY = 0.3e9
OVER = ("This model is too large for a run in Studio: its solve would need about {need} and Studio "
        "takes up to {limit}. Use a larger mesh.element_size{advice}, or run the document on the command line: "
        "simcase run model.json")
ORDER = " or element_order 1"


def profile_rows(tets, num_nodes: int) -> np.ndarray:
    """The length, in nodes, of each row of the lower profile in reverse Cuthill-McKee order, the diagonal included;
    ``tets`` are the elements' nodes, four or ten to a row."""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import reverse_cuthill_mckee
    tets = np.asarray(tets)
    k = tets.shape[1]
    rows, columns = np.repeat(tets, k, axis=1).ravel(), np.tile(tets, (1, k)).ravel()
    graph = csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, columns)), shape=(num_nodes, num_nodes))
    place = np.empty(num_nodes, dtype=np.int64)
    place[reverse_cuthill_mckee(graph, symmetric_mode=True)] = np.arange(num_nodes)
    first = np.arange(num_nodes)
    np.minimum.at(first, place[rows], place[columns])
    return (np.arange(num_nodes) - first + 1).astype(float)


def rows_of(mesh, element_order: int = 1) -> np.ndarray:
    """``profile_rows`` of the mesh that a solve at ``element_order`` uses."""
    if element_order == 2:
        from galerkin import QuadraticMesh3D
        mesh = QuadraticMesh3D(mesh)
    return profile_rows(mesh.tets, len(np.asarray(mesh.nodes)))


def profile_entries(tets, num_nodes: int) -> float:
    """The entries of the lower profile of a 3-component solid matrix."""
    return 9.0 * float(np.sum(profile_rows(tets, num_nodes)))


def memory(mesh, element_order: int = 1, bytes_per_entry: float = BYTES_PER_ENTRY, *, base_memory: float = BASE_MEMORY,
           rows=None) -> float:
    """The peak memory (bytes) of factoring the solid matrix on ``mesh``; ``rows`` are its ``rows_of`` when known."""
    rows = rows_of(mesh, element_order) if rows is None else rows
    return base_memory + bytes_per_entry * 9.0 * float(np.sum(rows))


def refusal(mesh, element_order: int = 1, bytes_per_entry: float = BYTES_PER_ENTRY, *, base_memory=BASE_MEMORY,
            seconds=None, advice: str | None = None) -> str | None:
    """Studio's words for a solve over ``MAXIMUM_MEMORY``, or over ``MAXIMUM_SECONDS`` where ``seconds(rows)`` estimates
    its time; else None. ``base_memory`` may be a function of the rows too. ``advice`` names what else than the element size makes the run smaller."""
    rows = rows_of(mesh, element_order)
    base_memory = base_memory(rows) if callable(base_memory) else base_memory
    need = memory(mesh, element_order, bytes_per_entry, base_memory=base_memory, rows=rows)
    time = None if seconds is None else seconds(rows)
    if need <= MAXIMUM_MEMORY and (time is None or time <= MAXIMUM_SECONDS):
        return None
    shown, limit = f"{need / 1e9:.1f} GB of memory", f"{MAXIMUM_MEMORY / 1e9:g} GB"
    if time is not None:
        shown, limit = f"{max(time / 60, 0.1):.2g} min and {shown}", f"{MAXIMUM_SECONDS / 60:g} min and {limit}"
    if advice is None:
        advice = ORDER if element_order == 2 else ""
    return OVER.format(need=shown, limit=limit, advice=advice)
