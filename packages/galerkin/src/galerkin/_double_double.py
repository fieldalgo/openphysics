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
    return _split_product(a, *_split(a), b)


def _split(a):
    """The high and low halves of ``a``, whose products are exact."""
    c = _SPLITTER * a
    high = c - (c - a)
    return high, a - high


def _split_product(a, ah, al, b):
    p = a * b
    bh, bl = _split(b)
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
        longest = np.argsort(-counts, kind="stable")                # rows by falling count: the k-th terms fill the first rows
        self.rows = rows
        self.place = np.empty(rows, dtype=int)
        self.place[longest] = np.arange(rows)
        filled = [int((counts > k).sum()) for k in range(int(counts.max()) if len(counts) else 0)]
        self.order = np.concatenate([order[starts[longest[:n]] + k] for k, n in enumerate(filled)] or [order[:0]])
        self.stops = np.cumsum(filled, dtype=int).tolist()

    def sum(self, terms):
        """The pair (rows,) of row sums of the pair ``terms`` (T,)."""
        hi, lo = np.zeros(self.rows), np.zeros(self.rows)
        high, low = terms[0][self.order], terms[1][self.order]
        start = 0
        for stop in self.stops:                                     # the k-th term of every row that has one
            n = stop - start
            hi[:n], e = two_sum(hi[:n], high[start:stop])
            e += low[start:stop]
            lo[:n] += e
            start = stop
        return two_sum(hi[self.place], lo[self.place])


class Product:
    """A sparse matrix of doubles times a pair."""

    def __init__(self, matrix):
        coo = matrix.tocoo()
        self.data, self.columns = np.asarray(coo.data, dtype=float), coo.col
        self.halves = _split(self.data)
        self.gather = Gather(coo.row, matrix.shape[0])

    def __call__(self, x):
        p, e = _split_product(self.data, *self.halves, x[0][self.columns])
        return self.gather.sum((p, e + self.data * x[1][self.columns]))
