# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Sparse products in double-double arithmetic (internal).

``np.longdouble`` is an 80-bit type on Linux x86_64 and plain double on Windows and macOS on ARM, so residuals
computed in it are not the same number everywhere. Here a value is a pair of doubles ``(hi, lo)``, the unevaluated
sum of both, built from the error-free sum (Knuth) and product (Dekker, Veltkamp splitting) of IEEE doubles: about
106 bits on every platform, the same bits everywhere. Row sums accumulate the first-order errors (the compensated
dot product of Ogita, Rump and Oishi, "Accurate sum and dot product", 2005), so a product is as accurate as if
computed in twice the working precision and then rounded.
"""
import numpy as np

_SPLITTER = 134217729.0                      # 2^27 + 1


def two_sum(a, b):
    """(s, e) with s = fl(a + b) and s + e = a + b exactly."""
    s = a + b
    t = s - a
    return s, (a - (s - t)) + (b - t)


def two_product(a, b):
    """(p, e) with p = fl(a b) and p + e = a b exactly (no overflow or underflow in the parts)."""
    p = a * b
    c = _SPLITTER * a
    ah = c - (c - a)
    al = a - ah
    c = _SPLITTER * b
    bh = c - (c - b)
    bl = b - bh
    return p, ((ah * bh - p) + ah * bl + al * bh) + al * bl


def add(x, y):
    """x + y of two pairs."""
    s, e = two_sum(x[0], y[0])
    return two_sum(s, e + (x[1] + y[1]))


def scale(x, c):
    """c x of a pair and a double."""
    p, e = two_product(x[0], c)
    return two_sum(p, e + x[1] * c)


def concatenate(pairs):
    return tuple(np.concatenate([p[k] for p in pairs]) for k in (0, 1))


class Gather:
    """Row sums of terms: ``index`` (T,) names the row of each term. The terms of a row are added in their order."""

    def __init__(self, index, rows):
        index = np.asarray(index)
        order = np.argsort(index, kind="stable")
        counts = np.bincount(index, minlength=rows)
        starts = np.concatenate([[0], np.cumsum(counts)[:-1]])
        self.rows, self.layers = rows, []
        for k in range(int(counts.max()) if len(counts) else 0):   # the k-th term of every row that has one
            has = np.flatnonzero(counts > k)
            self.layers.append((has if len(has) < rows else slice(None), order[starts[has] + k]))

    def sum(self, terms):
        """The pair (rows,) of row sums of the pair ``terms`` (T,)."""
        hi, lo = np.zeros(self.rows), np.zeros(self.rows)
        for has, position in self.layers:
            hi[has], e = two_sum(hi[has], terms[0][position])
            lo[has] += e + terms[1][position]
        return two_sum(hi, lo)


class Product:
    """A sparse matrix of doubles times a pair."""

    def __init__(self, matrix):
        coo = matrix.tocoo()
        self.data, self.columns = np.asarray(coo.data, dtype=float), coo.col
        self.gather = Gather(coo.row, matrix.shape[0])

    def __call__(self, x):
        p, e = two_product(self.data, x[0][self.columns])
        return self.gather.sum((p, e + self.data * x[1][self.columns]))
