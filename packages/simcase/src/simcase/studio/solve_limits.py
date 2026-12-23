# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The size of a factorization in memory, before it is made: Studio's bound for the kinds that factor a 3D solid.

``galerkin._pencil3d.factorize`` factors in the reverse Cuthill-McKee order, whose factor fills the profile: every
entry of a row from its first nonzero to the diagonal. The profile is counted from the mesh in milliseconds. It tells a
slender bar from a cube, which a count of nodes does not: a cube reaches the same memory with 0.4 times the nodes.

Measured on ``mechanics.prestressed_modes3d`` (x86-64, one thread, 2026-12-23), bars of 10 x 10 x 200 mm to cubes, both
element orders, 1.3e6 to 4.6e7 entries: 61 to 104 bytes of peak memory an entry above 3e6 entries, on top of 0.2 GB. At
the bound the longest of them took 163 s (100 modes).
"""

from __future__ import annotations

import numpy as np

#: the peak memory of a solve that Studio starts, bytes
MAXIMUM_MEMORY = 4e9
#: peak bytes an entry of the profile (real symmetric; both factors and the growth of their arrays) and without any
BYTES_PER_ENTRY = 110.0
BASE_MEMORY = 0.3e9
OVER = ("This model is too large for a run in Studio: its solve would need about {need:.1f} GB of memory and Studio "
        "takes up to {limit:g} GB. Use a larger mesh.element_size{order}, or run the document on the command line: "
        "simcase run model.json")
ORDER = " or element_order 1"


def profile_entries(tets, num_nodes: int) -> float:
    """The entries of the lower profile of a 3-component solid stiffness matrix in reverse Cuthill-McKee order;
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
    return 9.0 * float(np.sum(np.arange(num_nodes) - first + 1))


def memory(mesh, element_order: int = 1, bytes_per_entry: float = BYTES_PER_ENTRY) -> float:
    """The peak memory (bytes) of factoring the solid stiffness on ``mesh``."""
    if element_order == 2:
        from galerkin import QuadraticMesh3D
        mesh = QuadraticMesh3D(mesh)
    return BASE_MEMORY + bytes_per_entry * profile_entries(mesh.tets, len(np.asarray(mesh.nodes)))


def refusal(mesh, element_order: int = 1, bytes_per_entry: float = BYTES_PER_ENTRY) -> str | None:
    """Studio's words for a solve over ``MAXIMUM_MEMORY``, or None."""
    need = memory(mesh, element_order, bytes_per_entry)
    if need <= MAXIMUM_MEMORY:
        return None
    return OVER.format(need=need / 1e9, limit=MAXIMUM_MEMORY / 1e9, order=ORDER if element_order == 2 else "")
