# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Assembly of P1 tetrahedron matrices straight into CSR, a chunk of tetrahedra at a time.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).

A matrix assembled through a COO list holds one (row, column, value) triple per
element entry, 16 per tetrahedron for a scalar field and 144 for a vector field,
and SciPy then copies them once more to sum duplicates. On a mesh of millions of
tetrahedra those lists, not the matrix, set the peak memory. Here the sparsity
pattern is built first, from the tetrahedra's edges (the matrix's nonzeros are the
pairs of nodes that share a tetrahedron, and each node with itself), and the
element matrices of one chunk of tetrahedra at a time are added into the CSR data
at their positions. The peak is then the matrix plus one chunk.

The data are float64 for real element values and complex128 as soon as a chunk's values are complex (a complex
coefficient, such as a narrow duct's equivalent fluid); a complex value is never cast into a real matrix.

Meshes of at most ``COO_UP_TO`` tetrahedra keep the COO route, so their matrices stay bit for bit
those of before; the callers choose.

With ``OPENPHYSICS_GALERKIN_THREADS`` above one (``galerkin.core.threads``), the work of each chunk (its
element matrices, its entry positions, its sorted edge keys) runs on worker threads, at most one chunk
per thread ahead; the additions into the matrix and the merges of edge keys stay in chunk order on the
calling thread. Every entry is then summed in the same order as with one thread, so the matrix is the
same bit for bit for any thread count. With T threads the default chunk is CHUNK / T tetrahedra, so the
chunks in flight take about the memory of one chunk with one thread; the chunk size does not change the
order of the additions, so it changes no bit either.

The pattern is the one SciPy builds from the COO list (every pair of nodes of a
tetrahedron, explicit zeros kept, indices sorted within each row), and the index
type follows the rule of the COO route it replaces. Contributions to one entry are
added in the order of the tetrahedra; the COO route adds them in an order SciPy does
not specify, so the two agree to rounding, not bit for bit.
"""
import numpy as np

from . import threads as _parallel

#: meshes of at most this many tetrahedra keep the COO route (bit for bit the matrices of before): its
#: lists are then below about 0.8 GB for the elastic stiffness, and it is the faster route
COO_UP_TO = 1 << 17
#: tetrahedra per chunk: 65,536 tetrahedra of 3x3-block element matrices are 75 MB of values and positions
CHUNK = 1 << 16

_I = np.array([0, 0, 0, 1, 1, 2])
_J = np.array([1, 2, 3, 2, 3, 3])
_INT32_MAX = np.iinfo(np.int32).max


def _sorted_unique(keys):
    """The distinct values of an int64 array, sorted (by a sort: NumPy's hashing ``unique`` is far slower
    on these keys)."""
    keys = np.sort(keys)
    if len(keys):
        keep = np.empty(len(keys), dtype=bool)
        keep[0] = True
        np.not_equal(keys[1:], keys[:-1], out=keep[1:])
        keys = keys[keep]
    return keys


def _edges(tets, n, chunk=None):
    """``(lo, hi, used)``: the distinct edges lo < hi of the tetrahedra (int64, sorted by lo N + hi) and
    which nodes the tetrahedra use."""
    chunk = _chunk(chunk)
    merged = np.empty(0, dtype=np.int64)
    pending, size = [], 0
    used = np.zeros(n, dtype=bool)

    def chunk_keys(start):
        t = np.asarray(tets[start:start + chunk], dtype=np.int64)
        a, b = t[:, _I].ravel(), t[:, _J].ravel()
        lo, hi = np.minimum(a, b), np.maximum(a, b)
        off = lo != hi
        return t, _sorted_unique(lo[off] * n + hi[off])
    for t, keys in _parallel.ordered_stream(chunk_keys, range(0, len(tets), chunk)):
        used[t.ravel()] = True
        pending.append(keys)
        size += len(pending[-1])
        if size > 2 * len(merged) + 6 * chunk:     # merge now and then: memory stays near the edge count
            merged = _sorted_unique(np.concatenate([merged, *pending]))
            pending, size = [], 0
    edges = _sorted_unique(np.concatenate([merged, *pending])) if pending else merged
    del merged, pending
    lo, hi = np.divmod(edges, n) if n else (edges, edges)
    return lo, hi, used


def edges(tets, num_nodes, chunk=None):
    """(E, 2) int64: each pair of distinct nodes that share a tetrahedron once, the smaller first.

    The graph of these pairs has the connections, and so the connected components, of the graph of
    the six edges of every tetrahedron, without its 6 T rows."""
    lo, hi, _ = _edges(tets, int(num_nodes), chunk)
    return np.column_stack([lo, hi])


class NodePattern:
    """The CSR pattern of node pairs that share a tetrahedron (each used node with itself included).

    ``indptr`` (N + 1,) and ``indices`` (nnz,) are int64, sorted within each row; ``keys`` (nnz,) are the
    sorted ``row * N + column`` of the entries, by which ``position`` finds an entry.
    """

    def __init__(self, tets, num_nodes, chunk=None):
        n = int(num_nodes)
        lo, hi, used = _edges(tets, n, chunk)
        diagonal = np.flatnonzero(used).astype(np.int64)
        keys = np.concatenate([lo * n + hi, hi * n + lo, diagonal * n + diagonal])
        del lo, hi, diagonal
        keys.sort()
        self.num_nodes = n
        self.keys = keys
        rows = keys // n if n else keys
        self.indptr = np.zeros(n + 1, dtype=np.int64)
        np.cumsum(np.bincount(rows, minlength=n), out=self.indptr[1:])
        self.indices = keys - rows * n
        del rows

    @property
    def nnz(self):
        return len(self.keys)

    def position(self, rows, cols):
        """Positions in ``indices`` of the entries (rows, cols), which must be in the pattern."""
        return np.searchsorted(self.keys, rows * self.num_nodes + cols)


def _chunk(chunk):
    """The chunk size: the caller's, else CHUNK divided among the worker threads (at least 4,096)."""
    return chunk or max(CHUNK // _parallel.thread_count(), 4096)


def _index_type(fits):
    return np.int32 if fits else np.int64


def _values(element_values):
    """A chunk's element values as float64, or complex128 when they are complex; anything else is refused.

    Real values take the same float64 conversion as before, so a real matrix is unchanged bit for bit.
    """
    values = np.asarray(element_values)
    if values.dtype.kind in "biuf":
        return values.astype(float, copy=False)
    if values.dtype.kind == "c":
        return values.astype(complex, copy=False)
    raise TypeError(f"element values must be real or complex numbers, not {values.dtype}")


def _accumulate(data, positions, values):
    """``data`` with ``values`` added at ``positions`` (``np.add.at``), promoted to complex128 the first time
    a chunk is complex (exactly: the real entries summed so far are kept). A complex value is never cast into
    a real buffer; reaching one is an error, not a dropped imaginary part."""
    if values.dtype.kind == "c" and data.dtype.kind != "c":
        data = data.astype(complex)
    if values.dtype.kind == "c" and data.dtype.kind != "c":       # unreachable: the promotion above
        raise TypeError("complex element values would be cast into a real matrix")
    np.add.at(data, positions, values)
    return data


def scalar_csr(pattern, tets, element, coo_length, chunk=None):
    """(data, indices, indptr) of the scalar matrix with element matrices ``element(start, stop)`` (C, 4, 4).

    ``data`` is float64 for real element values and complex128 as soon as any chunk is complex.

    ``coo_length`` is the length of the COO list the replaced route built; with the matrix size it decides
    32- or 64-bit indices as that route did.
    """
    chunk = _chunk(chunk)
    data = np.zeros(pattern.nnz)

    def work(start):
        stop = min(start + chunk, len(tets))
        t = np.asarray(tets[start:stop], dtype=np.int64)
        rows = np.repeat(t, 4, axis=1).ravel()
        cols = np.tile(t, (1, 4)).ravel()
        values = _values(element(start, stop)).reshape(-1)
        return pattern.position(rows, cols), values
    for positions, values in _parallel.ordered_stream(work, range(0, len(tets), chunk)):
        data = _accumulate(data, positions, values)
    index = _index_type(max(pattern.num_nodes, coo_length) <= _INT32_MAX)
    return data, pattern.indices.astype(index), pattern.indptr.astype(index)


def vector_csr(pattern, tets, element, coo_length, chunk=None):
    """(data, indices, indptr) of the 3-component vector matrix, degrees of freedom 3 node + component.

    ``element(start, stop)`` gives (C, 4, 3, 4, 3) element matrices ``[t, a, i, b, j]`` coupling component
    i of local node a with component j of local node b. Row 3 n + i holds, for each neighbour m of node n
    in column order, the three columns 3 m, 3 m + 1, 3 m + 2. ``data`` is float64 for real element values and
    complex128 as soon as any chunk is complex.
    """
    n = pattern.num_nodes
    nptr = pattern.indptr
    degree = np.diff(nptr)
    chunk = _chunk(chunk)
    data = np.zeros(9 * pattern.nnz)
    component = np.arange(3)

    def work(start):
        stop = min(start + chunk, len(tets))
        t = np.asarray(tets[start:stop], dtype=np.int64)
        r = np.repeat(t[:, :, None], 4, axis=2)                       # (C, a, b): row node
        q = pattern.position(r.ravel(), np.tile(t, (1, 4)).ravel()).reshape(r.shape)
        base = 9 * nptr[r] + 3 * (q - nptr[r])                       # (C, a, b)
        width = 3 * degree[t]                                         # (C, a): entries in each row of node a
        pos = (base[:, :, None, :, None] + (width[:, :, None] * component)[:, :, :, None, None]
               + component[None, None, None, None, :])
        values = _values(element(start, stop))
        return pos.reshape(-1), values.reshape(-1)
    for positions, values in _parallel.ordered_stream(work, range(0, len(tets), chunk)):
        data = _accumulate(data, positions, values)
    index = _index_type(max(3 * n, coo_length) <= _INT32_MAX)
    indptr = np.empty(3 * n + 1, dtype=index)
    indptr[:-1] = (9 * nptr[:-1, None] + 3 * degree[:, None] * component).reshape(-1)
    indptr[-1] = 9 * pattern.nnz
    # Entry k of node row n (k = 0 .. degree - 1, column node m) gives, in row 3 n + i, the entries
    # 9 nptr[n] + 3 i degree[n] + 3 k + j with columns 3 m + j.
    indices = np.empty(9 * pattern.nnz, dtype=index)
    row_node = np.repeat(np.arange(n, dtype=np.int64), degree)
    first = 9 * nptr[row_node] + 3 * (np.arange(pattern.nnz, dtype=np.int64) - nptr[row_node])
    for i in range(3):
        at = first + 3 * i * degree[row_node]
        for j in range(3):
            indices[at + j] = 3 * pattern.indices + j
    return data, indices, indptr


