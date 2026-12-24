# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module: what the state-space models of heat and of structures share."""
from collections.abc import Mapping

import numpy as np
from scipy.sparse.linalg import splu

from ._public import refuse_text
from .core.checks import real_array

#: a vector is dropped when less than this fraction of it is new
DEPENDENT = 1e-10
#: part of an input's root mean square above the range of a model that warns
FAST = 0.1
#: cells per block of ``share_above``
BLOCK = 2 ** 16
#: entries of the factors of a cube with n equations and r entries per row, over n^(4/3) r^(1/2): measured 5 to 6 at 9,000 to 30,000 equations
COMPACT_FILL = 6.0


def face_tag(value):
    if not isinstance(value, str):
        raise ValueError("faces must be an exterior face tag")
    return value


def history(names, time, inputs):
    """(times, (time, input) table) of a checked history."""
    refuse_text("time", time)
    t = real_array(time, "time")
    if t.ndim != 1 or len(t) < 2 or np.any(np.diff(t) <= 0):
        raise ValueError("time must be a sequence of at least two increasing numbers")
    if not isinstance(inputs, Mapping) or set(inputs) != set(names):
        raise ValueError(f"inputs must give exactly the inputs {list(names)}")
    table = np.empty((len(t), len(names)))
    for column, name in enumerate(names):
        refuse_text(f"inputs[{name!r}]", inputs[name])
        values = real_array(inputs[name], f"inputs[{name!r}]")
        if values.shape not in ((), (len(t),)):
            raise ValueError(f"inputs[{name!r}] must be one number or one per time, ({len(t)},)")
        table[:, column] = values
    return t, table


def jumping(names, t, table, shortest):
    """The names of the inputs that change by more than half their range within some window shorter than ``shortest``, as text."""
    last = np.searchsorted(t, t + shortest * (1 - 1e-9), side="left") - 1
    first = np.arange(len(t))
    # Largest and smallest value in windows of 2^level times; two of them cover any window.
    level = np.frexp(last - first + 1)[1] - 1
    high = low = table
    change = np.zeros_like(table)
    for power in range(int(level.max()) + 1):
        if power:
            half = 2 ** (power - 1)
            high, low = np.maximum(high[:-half], high[half:]), np.minimum(low[:-half], low[half:])
        at = np.flatnonzero(level == power)
        end = last[at] - 2 ** power + 1
        change[at] = np.maximum(high[at], high[end]) - np.minimum(low[at], low[end])
    jumps = np.any((change > 0.5 * np.ptp(table, axis=0)) & (change > 0), axis=0)
    return ", ".join(repr(name) for name, jump in zip(names, jumps) if jump)


def fast_parts(names, t, table, limit):
    """The inputs with more than ``FAST`` of their root mean square above ``limit`` (Hz), with that part, as text."""
    share = share_above(t, table, limit)
    return ", ".join(f"{name!r} {part:.0%}" for name, part in zip(names, share) if part > FAST)


def share_above(t, table, limit):
    """(input,) part of the root mean square of each input, linear between the times, that oscillates faster than ``limit`` (Hz).

    The history is cut into blocks. In each the straight line between its ends counts as slow; what is left is averaged over cells of an
    eighth of the shortest slow period, and its Fourier sum up to ``limit`` is taken from the whole.
    """
    step = 1 / (8 * limit)
    cells = max(1, int(np.ceil((t[-1] - t[0]) / step)))
    share = np.zeros(table.shape[1])
    for column in np.flatnonzero(np.ptp(table, axis=0) > 0):
        u, whole, fast = table[:, column], 0.0, 0.0
        for first in range(0, cells, BLOCK):
            edges = np.linspace(t[0] + first * step, min(t[0] + (first + BLOCK) * step, t[-1]), min(BLOCK, cells - first) + 1)
            inside = t[(t > edges[0]) & (t < edges[-1])]
            times, place = np.unique(np.concatenate([edges, inside]), return_index=True)
            values = np.interp(times, t, u)
            line = np.interp(times, edges[[0, -1]], values[[0, -1]])
            size, rest = np.diff(times), values - line

            def square(v):
                return float(np.sum(size * (v[1:] ** 2 + v[1:] * v[:-1] + v[:-1] ** 2)) / 3)

            mean = np.add.reduceat(size * (rest[1:] + rest[:-1]) / 2, np.flatnonzero(place[:-1] < len(edges))) / np.diff(edges)
            length = edges[-1] - edges[0]
            frequency = np.arange(len(mean) // 2 + 1) / length
            slow = frequency <= limit * (1 + 1e-9)
            power = np.abs(np.fft.rfft(mean) / len(mean) / np.sinc(np.arange(len(frequency)) / len(mean))) ** 2
            power[1:] *= 2
            whole += square(values)
            fast += max(square(rest) - length * float(np.sum(power[slow])), 0.0)
        share[column] = np.sqrt(fast / whole)
    return share


def angular(frequency):
    refuse_text("frequency", frequency)
    omega = 2 * np.pi * np.atleast_1d(real_array(frequency, "frequency"))
    if omega.ndim != 1 or np.any(omega < 0):
        raise ValueError("frequency must be a sequence of nonnegative numbers")
    return omega


def check_records(value, what, kinds, hint=""):
    if not isinstance(value, Mapping) or not value:
        raise ValueError(f"{what} must map names to {what[:-1]} records")
    for name, record in value.items():
        if not isinstance(name, str) or not name:
            raise ValueError(f"{what} names must be text")
        if not isinstance(record, kinds):
            raise TypeError(f"{what}[{name!r}] must be one of {', '.join(k.__name__ for k in kinds)}" + ("; " + hint if hint else ""))


def factor(matrix):
    """LU of a matrix whose symmetric real part is positive definite: diagonal pivots are safe and keep the fill low.

    MemoryError with the size when it does not fit.
    """
    matrix = matrix.tocsc()
    try:
        return splu(matrix, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
    except (MemoryError, SystemError) as failure:
        # SuperLU reports a failed allocation as "gstrf was called with invalid arguments".
        if isinstance(failure, SystemError) and "gstrf" not in str(failure):
            raise
        size = matrix.shape[0]
        # Entries of the factors of cubes (measured); a value and a 4-byte index each.
        needed = COMPACT_FILL * size ** (4 / 3) * np.sqrt(matrix.nnz / size) * (matrix.dtype.itemsize + 4)
        raise MemoryError(f"not enough memory to factor the {size:,} equations of this mesh: for a compact body of that size the factors take very "
                          f"roughly {needed / 2 ** 30:.1f} GiB, for a thin or slender one less. Use fewer cells, or cut the body at its symmetry "
                          "planes") from failure


def extend(basis, block, capacity):
    """``basis`` and the new directions of ``block``, orthonormal in the capacity. Earlier vectors are never dropped or mixed."""
    for column in block.T:
        start = np.sqrt(column @ (capacity @ column))
        if not start > 0:
            continue
        v = column / start
        for _ in range(2):
            if basis.shape[1]:
                v = v - basis @ (basis.T @ (capacity @ v))
        left = np.sqrt(v @ (capacity @ v))
        if left > DEPENDENT:
            basis = np.column_stack([basis, v / left])
    return basis
