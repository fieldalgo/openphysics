# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Cholesky factor of a sparse symmetric positive definite matrix of a 3D mesh, by dense fronts.

Internal module, consistent units: not part of galerkin's public API. The multifrontal method on the separators of
``core.dissection``: the unknowns of a separator (or of a part that is not cut further) are eliminated together in one
dense front, whose rows are these unknowns and the later ones they are coupled to, and what is left on the later ones
is added to the front of the separator above. LAPACK's ``potrf`` and BLAS's ``trsm`` and ``syrk`` (SciPy's) do the
arithmetic, at the speed of dense matrix products and half that of an LU factor, on one thread (``core.blas_threads``). For 65,223 unknowns of ten-node
elasticity: 6 s, where SuperLU takes 35 s with minimum degree and 20 s in this order.
"""
import numpy as np
import scipy.sparse as sp
from scipy.linalg import blas, lapack

from .blas_threads import one_blas_thread
from .dissection import backward_error, separator_tree

#: A pivot at most this part of its diagonal entry is rounding: what was subtracted from the entry took all its digits.
ROUNDING_PIVOT = 1e3 * np.finfo(float).eps
#: The largest backward error of the check solve, that of ``dissection.dissected_factor``.
CHECKED = 1e-10


class NotPositive(ValueError):
    """The matrix is not positive definite to working precision: a pivot is not positive or is rounding, or a solve is off."""


class Fronts:
    """The order of elimination and the dense fronts of a matrix pattern: ``Fronts(matrix, points, groups).factor(matrix)``.

    matrix: square CSC with a symmetric pattern, of which only the pattern is read here. points: (N, 3) positions of the
    unknowns; groups: equal integers for the unknowns of one node (None: one each). ``factor`` may be called again with
    other values on the same pattern."""

    def __init__(self, matrix, points, groups=None):
        if len(matrix.shape) != 2 or matrix.shape[0] != matrix.shape[1]:
            raise ValueError(f"the matrix must be square, not {matrix.shape}")
        if not matrix.has_canonical_format:
            raise ValueError("the matrix must hold each entry once, in order (sum_duplicates)")
        if not np.all(np.isfinite(points)):
            raise ValueError("points must be finite")
        across = sp.csc_matrix((np.ones(matrix.nnz, dtype=np.int8), matrix.indices, matrix.indptr), shape=matrix.shape).tocsr()
        if not (np.array_equal(across.indptr, matrix.indptr) and np.array_equal(across.indices, matrix.indices)):
            raise ValueError("the pattern of the matrix must be symmetric: give both triangles")
        self.shape, self.pattern = matrix.shape, (matrix.indptr.copy(), matrix.indices.copy())
        self.order, self.ends, self.parent = separator_tree(matrix, points, groups)
        # the lower triangle in the new order, holding for each entry where it stands in ``matrix.data``
        standing = sp.csc_matrix((np.arange(1, matrix.nnz + 1), matrix.indices, matrix.indptr), shape=matrix.shape)
        lower = sp.tril(standing[self.order][:, self.order], format="csc")
        lower.sort_indices()
        self.standing, first = lower.data - 1, lower.indptr[:-1]
        if not np.all(np.diff(lower.indptr)) or not np.array_equal(lower.indices[first], np.arange(matrix.shape[0])):
            raise NotPositive("a diagonal entry is missing")
        self.diagonal = self.standing[first]
        self.fronts, below = [], [[] for _ in self.parent]
        for i, above in enumerate(self.parent):
            start, end = self.ends[i], self.ends[i + 1]
            entries = slice(lower.indptr[start], lower.indptr[end])
            row = lower.indices[entries]
            rows = np.unique(np.concatenate([row[row >= end], *(self.fronts[k][0] for k in below[i])]))
            rows = rows[rows >= end].astype(int)
            own, height = end - start, end - start + len(rows)

            def place(r):
                """Where the unknowns ``r`` stand in the front."""
                return np.where(r < end, r - start, own + np.searchsorted(rows, r))
            at = place(row) + height * np.repeat(np.arange(own), np.diff(lower.indptr[start:end + 1]))
            self.fronts.append((rows, entries, at, [(k, _blocks(place(self.fronts[k][0]), own)) for k in below[i]]))
            if above >= 0 and len(rows):
                below[above].append(i)

    def numbers(self):
        """``(stored, held)``: the numbers of the factor's blocks, and the most that ``factor`` holds at once: the blocks
        made so far, the updates that wait for the front above, and the front at work, twice while its own block is
        copied."""
        stored = waiting = held = 0
        size = {}
        for i, (rows, _entries, _at, moves) in enumerate(self.fronts):
            own, left = int(self.ends[i + 1] - self.ends[i]), len(rows)
            block, update = own * (own + left), left * left
            held = max(held, stored + waiting + block + update)
            waiting -= sum(size.pop(k) for k, _ in moves)
            stored += block
            held = max(held, stored + waiting + block + update)
            if left:
                size[i] = update
                waiting += update
        return stored, held

    def factor(self, matrix):
        """The ``CholeskyFactor`` of ``matrix``, a CSC matrix with the pattern given before; NotPositive as there."""
        if matrix.shape != self.shape or not all(map(np.array_equal, (matrix.indptr, matrix.indices), self.pattern)):
            raise ValueError("the matrix does not have the pattern of these fronts")
        return CholeskyFactor(matrix, fronts=self)


class CholeskyFactor:
    """``CholeskyFactor(matrix, points, groups).solve(b)`` for a real symmetric positive definite CSC ``matrix``.

    points and groups as for ``Fronts``, or ``fronts``, those of the pattern made before. The factor is that of the lower
    triangle; the check solve uses both, so that values that differ across the diagonal by less than about 1e-10 of the largest pass
    unseen with the answer of the lower one. NotPositive where a pivot is not positive or at rounding level of its diagonal entry, or where a check solve is
    off: the caller then takes a factor with pivoting. ``nnz``: the numbers held; ``pivots`` (N,): those of L D L^T,
    in the order of elimination."""

    def __init__(self, matrix, points=None, groups=None, *, fronts=None):
        fronts = Fronts(matrix, points, groups) if fronts is None else fronts
        self.shape, self.order = matrix.shape, fronts.order
        values = matrix.data[fronts.standing]
        with one_blas_thread():
            self.steps = self._eliminated(fronts, values)
        self.pivots = np.concatenate([np.zeros(0), *(np.diagonal(diagonal) ** 2 for _at, diagonal, _below, _rows in self.steps)])
        if not np.all(self.pivots > ROUNDING_PIVOT * matrix.data[fronts.diagonal]):
            raise NotPositive("a pivot of the matrix is at rounding level")
        if len(self.pivots) and not backward_error(matrix, self) <= CHECKED:
            raise NotPositive("the factor does not solve the matrix")
        self.nnz = sum(diagonal.size + (0 if below is None else below.size) for _at, diagonal, below, _rows in self.steps)

    @staticmethod
    def _eliminated(fronts, values):
        """``[(places, diagonal block, block below it or None, its rows)]`` of the fronts that hold unknowns."""
        steps, updates = [], {}
        for i, (rows, entries, at, moves) in enumerate(fronts.fronts):
            start, end = fronts.ends[i], fronts.ends[i + 1]
            own = end - start
            front = np.zeros(own * (own + len(rows)))
            front[at] = values[entries]                                      # the pattern holds no entry twice
            front = front.reshape((own + len(rows), own), order="F")
            update = np.zeros((len(rows), len(rows)), order="F")
            for k, blocks in moves:
                left = updates.pop(k)
                for into, y, x, top, bottom, first, last in blocks:
                    (update if into else front)[y:y + bottom - top, x:x + last - first] += left[top:bottom, first:last]
            if own:
                diagonal, failed = lapack.dpotrf(front[:own], lower=1, clean=0)
                if failed:
                    raise NotPositive("the matrix is not positive definite to working precision")
                below = None
                if len(rows):
                    below = blas.dtrsm(1.0, diagonal, front[own:], side=1, lower=1, trans_a=1)
                    update = blas.dsyrk(-1.0, below, beta=1.0, c=update, lower=1, overwrite_c=1)
                steps.append((slice(start, end), diagonal, below, rows))
            if len(rows):
                updates[i] = update
        return steps

    def solve(self, b, trans="N"):
        """x (N,) or (N, K) of ``matrix x = b``, complex for a complex b; ``trans`` is taken and changes nothing, as the matrix
        is real and symmetric."""
        b = np.asarray(b)
        if b.ndim not in (1, 2) or len(b) != self.shape[0]:
            raise ValueError(f"b must have shape ({self.shape[0]},) or ({self.shape[0]}, K), not {b.shape}")
        if np.iscomplexobj(b):
            columns = b if b.ndim == 2 else b[:, None]
            parts = self.solve(np.concatenate([columns.real, columns.imag], axis=1))
            count = columns.shape[1]
            return (parts[:, :count] + 1j * parts[:, count:]).reshape(b.shape)
        b = b.astype(float)
        x = np.array(b[self.order] if b.ndim == 2 else b[self.order, None], order="F")
        with one_blas_thread():
            for at, diagonal, below, rows in self.steps:
                x[at] = blas.dtrsm(1.0, diagonal, x[at], lower=1)
                if below is not None:
                    x[rows] -= blas.dgemm(1.0, below, x[at])
            for at, diagonal, below, rows in reversed(self.steps):
                left = x[at] if below is None else x[at] - blas.dgemm(1.0, below, x[rows], trans_a=1)
                x[at] = blas.dtrsm(1.0, diagonal, left, lower=1, trans_a=1)
        out = np.empty_like(x)
        out[self.order] = x
        return out.reshape(b.shape)


def _blocks(place, own):
    """How the lower triangle of a part's update is added to the front above it, at the places ``place`` (increasing), as
    blocks of neighbouring places: ``(into, y, x, top, bottom, first, last)``, the rows top to bottom and columns first to
    last of the update, to row y and column x of the front's own columns (into 0) or of its update (into 1)."""
    cuts = (np.flatnonzero((np.diff(place) != 1) | (place[1:] == own)) + 1).tolist()
    runs = list(zip([0, *cuts], [*cuts, len(place)]))
    blocks = []
    for k, (first, last) in enumerate(runs):
        into = int(place[first] >= own)
        shift = own * into
        blocks += [(into, int(place[top]) - shift, int(place[first]) - shift, top, bottom, first, last) for top, bottom in runs[k:]]
    return blocks


class IndefiniteFactor:
    """``IndefiniteFactor(matrix, fronts=fronts)``: L D L^T of a real symmetric CSC ``matrix`` that need not be definite,
    by the dense fronts of its pattern (``Fronts``), and ``negative``, how many of its eigenvalues are negative (Sylvester:
    the inertia of D). Each front's own block is factored by LAPACK's Bunch-Kaufman ``sytrf`` (``scipy.linalg.ldl``),
    1 x 1 and 2 x 2 pivots chosen within that block only: no pivot is passed on to the front above. NotPositive (its
    name kept for the callers' one exception) where a 1 x 1 pivot is at rounding level of its diagonal entry, a 2 x 2
    pivot's smaller eigenvalue at rounding level of its largest entry, or a check solve is off: the caller then counts
    another way. The first pivot refused ends the factor before anything is divided by it. ``nnz``: the numbers held;
    ``pairs``: how many 2 x 2 pivots; ``smallest``: the smallest of those ratios; ``backward``: the check solve's
    backward error."""

    def __init__(self, matrix, *, fronts):
        if matrix.shape != fronts.shape or not all(map(np.array_equal, (matrix.indptr, matrix.indices), fronts.pattern)):
            raise ValueError("the matrix does not have the pattern of these fronts")
        self.shape, self.order = matrix.shape, fronts.order
        values = matrix.data[fronts.standing]
        given = np.abs(matrix.data[fronts.diagonal])                     # in the order of elimination
        with one_blas_thread():
            self.steps, self.negative, self.pairs, self.smallest = self._eliminated(fronts, values, given)
        self.backward = backward_error(matrix, self) if self.shape[0] else 0.0
        if not self.backward <= CHECKED:
            raise NotPositive("the factor does not solve the matrix")
        self.nnz = sum(lt.size + (0 if below is None else below.size) for _at, _p, lt, _d, below, _rows in self.steps)

    @staticmethod
    def _pivots(d):
        """``(a, b, pairs)`` of a block-diagonal D from ``scipy.linalg.ldl``: its diagonal, its subdiagonal, and the first
        places of its 2 x 2 blocks."""
        a, b = np.diagonal(d).copy(), np.diagonal(d, -1).copy()
        return a, b, np.flatnonzero(b != 0)

    @classmethod
    def _eliminated(cls, fronts, values, given):
        from scipy.linalg import ldl
        steps, updates, negative, pairs_found, smallest = [], {}, 0, 0, np.inf
        for i, (rows, entries, at, moves) in enumerate(fronts.fronts):
            start, end = fronts.ends[i], fronts.ends[i + 1]
            own = end - start
            front = np.zeros(own * (own + len(rows)))
            front[at] = values[entries]
            front = front.reshape((own + len(rows), own), order="F")
            update = np.zeros((len(rows), len(rows)), order="F")
            for k, blocks in moves:
                left = updates.pop(k)
                for into, y, x, top, bottom, first, last in blocks:
                    (update if into else front)[y:y + bottom - top, x:x + last - first] += left[top:bottom, first:last]
            if own:
                lu, d, perm = ldl(front[:own], lower=True, hermitian=False, check_finite=False)
                lt = np.asfortranarray(lu[perm])                         # unit lower triangular
                a, b, pairs = cls._pivots(d)
                scale = given[start:end][perm]
                single = np.ones(own, bool)
                single[pairs] = single[pairs + 1] = False
                # each pivot against the diagonal entries it came from; the first one at rounding level ends the factor,
                # before anything is divided by it
                # as the count it stands in for: |pivot| > ROUNDING_PIVOT |diagonal entry|, without dividing by either
                if not np.all(np.abs(a[single]) > ROUNDING_PIVOT * scale[single]):
                    raise NotPositive("a pivot of the matrix is at rounding level")
                negative += int(np.count_nonzero(a[single] < 0))
                kept = single & (scale > 0)
                if kept.any():
                    smallest = min(smallest, float((np.abs(a[kept]) / scale[kept]).min()))
                if len(pairs):
                    p, q = a[pairs], a[pairs + 1]
                    r = b[pairs]
                    det = p * q - r * r
                    half, mid = np.sqrt(((p - q) / 2) ** 2 + r * r), (p + q) / 2
                    small = np.minimum(np.abs(mid - half), np.abs(mid + half))
                    # a 2 x 2 pivot is taken where its diagonal is small: its smaller eigenvalue against its largest entry
                    big = np.maximum(np.maximum(np.abs(p), np.abs(q)), np.abs(r))
                    if not np.all(small > ROUNDING_PIVOT * big):
                        raise NotPositive("a 2 x 2 pivot of the matrix is at rounding level")
                    negative += int(np.count_nonzero(det < 0)) + 2 * int(np.count_nonzero((det > 0) & (mid < 0)))
                    pairs_found += len(pairs)
                    smallest = min(smallest, float((small / big).min()))
                below = None
                if len(rows):
                    w = blas.dtrsm(1.0, lt, np.asfortranarray(front[own:][:, perm]), side=1, lower=1, trans_a=1, diag=1)
                    below = cls._divided(w, a, b, pairs)                 # L21 = W D^-1
                    update = blas.dgemm(-1.0, below, w, beta=1.0, c=update, trans_b=1, overwrite_c=1)
                steps.append((slice(start, end), perm, lt, (a, b, pairs), below, rows))
            if len(rows):
                updates[i] = update
        return steps, negative, pairs_found, smallest

    @staticmethod
    def _divided(w, a, b, pairs):
        """``w D^-1`` for the block-diagonal D of ``_pivots``: its 1 x 1 pivots divide their own columns only."""
        out = np.empty_like(w)
        single = np.ones(len(a), bool)
        single[pairs] = single[pairs + 1] = False
        out[:, single] = w[:, single] / a[single]
        if len(pairs):
            p, q, r = a[pairs], a[pairs + 1], b[pairs]
            det = p * q - r * r
            x, y = w[:, pairs], w[:, pairs + 1]
            out[:, pairs] = (x * q - y * r) / det
            out[:, pairs + 1] = (y * p - x * r) / det
        return np.asfortranarray(out)

    def solve(self, b, trans="N"):
        """x (N,) or (N, K) of ``matrix x = b``; ``trans`` is taken and changes nothing (the matrix is symmetric)."""
        b = np.asarray(b, dtype=float)
        if b.ndim not in (1, 2) or len(b) != self.shape[0]:
            raise ValueError(f"b must have shape ({self.shape[0]},) or ({self.shape[0]}, K), not {b.shape}")
        x = np.array(b[self.order] if b.ndim == 2 else b[self.order, None], order="F")
        with one_blas_thread():
            for at, perm, lt, (a, d, pairs), below, rows in self.steps:
                z = blas.dtrsm(1.0, lt, np.asfortranarray(x[at][perm]), lower=1, diag=1)
                if below is not None:
                    x[rows] -= blas.dgemm(1.0, below, z)
                x[at] = self._divided(z.T, a, d, pairs).T                # D^-1 z, in the permuted places for now
            for at, perm, lt, (a, d, pairs), below, rows in reversed(self.steps):
                z = x[at] if below is None else x[at] - blas.dgemm(1.0, below, x[rows], trans_a=1)
                y = blas.dtrsm(1.0, lt, np.asfortranarray(z), lower=1, trans_a=1, diag=1)
                back = np.empty_like(y)
                back[perm] = y
                x[at] = back
        out = np.empty_like(x)
        out[self.order] = x
        return out.reshape(b.shape)
