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
    """The names of the inputs that change by more than half their range within less than ``shortest``, as text."""
    change = np.abs(np.diff(table, axis=0))
    jumps = np.any((change > 0.5 * np.ptp(table, axis=0)) & (change > 0) & (np.diff(t)[:, None] < shortest * (1 - 1e-9)), axis=0)
    return ", ".join(repr(name) for name, jump in zip(names, jumps) if jump)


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
    """LU of a matrix whose symmetric real part is positive definite: diagonal pivots are safe and keep the fill low."""
    return splu(matrix.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})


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
