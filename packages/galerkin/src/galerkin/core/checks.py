# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Numeric input checks shared by the physics modules.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).

``real_array`` and ``finite_scalar`` return NumPy numbers, so they refuse JAX
and PyTorch arrays rather than silently cutting a derivative. A solver that
differentiates uses ``real_value``, which runs the same checks on a snapshot
and returns the value itself.
"""
import itertools
from collections.abc import Sequence

import numpy as np

from .backend import is_live, lift, live_namespace, namespace, require_float64, to_numpy


def contains_live(value):
    """Whether ``value`` is, or a (nested) list or tuple holds, a JAX or PyTorch array."""
    if isinstance(value, (list, tuple)):
        return any(contains_live(v) for v in value)
    return is_live(value)


def _stacked(xp, value):
    if isinstance(value, (list, tuple)):
        return xp.stack([_stacked(xp, v) for v in value])
    return lift(xp, value, xp.float64)


def _leaves(value):
    if isinstance(value, (list, tuple)):
        return [leaf for v in value for leaf in _leaves(v)]
    return [value]


def refuse_live(value, name):
    """Raise TypeError if ``value`` holds a JAX or PyTorch array: the caller computes with NumPy.

    Lists and tuples are searched too: NumPy would otherwise convert their live
    elements silently.
    """
    if contains_live(value):
        raise TypeError(f"{name}: this computation runs on NumPy and would cut the derivative "
                        "of a JAX or PyTorch value; pass NumPy numbers")


def real_array(value, name):
    """A new float array of finite real numbers.

    Rejects booleans (alone or as elements of a list or tuple, before NumPy can
    coerce them to numbers), non-real dtypes, nonfinite values and values that
    overflow on conversion to float. The result never aliases ``value``.
    JAX and PyTorch arrays are refused (TypeError); see ``real_value``.
    """
    refuse_live(value, name)
    if isinstance(value, (bool, np.bool_)) or (
            isinstance(value, (list, tuple)) and any(isinstance(v, (bool, np.bool_)) for v in value)):
        raise ValueError(f"{name} must not contain booleans")
    a = np.asarray(value)
    if a.dtype.kind not in "iuf" or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must contain finite real numbers")
    with np.errstate(over="ignore", invalid="ignore"):
        out = np.array(a, dtype=float, copy=True)
    if not np.all(np.isfinite(out)):
        raise ValueError(f"{name} exceeds floating-point range")
    return out


def real_value(value, name):
    """``real_array(value, name)``, except that a JAX or PyTorch value stays live.

    A live value gets the same checks on a snapshot of its numbers and is
    returned as a float64 array in its own library, carrying its derivative.
    A list or tuple holding live elements becomes one stacked array.
    """
    if not contains_live(value):
        return real_array(value, name)
    if not is_live(value):
        xp = live_namespace(*_leaves(value))
        require_float64(xp, name)
        value = _stacked(xp, value)
    real_array(to_numpy(value), name)
    xp = namespace(value)
    require_float64(xp, name)
    return xp.astype(value, xp.float64)


def finite_scalar(value, label):
    """A finite real scalar as float; booleans and JAX or PyTorch arrays are rejected."""
    refuse_live(value, label)
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{label} must be a finite real scalar")
    a = float(a)
    if not np.isfinite(a):
        raise ValueError(f"{label} must be a finite real scalar")
    return a


def optional_nonnegative_scalar(value, name):
    if value is None:
        return 0.0
    scalar = finite_scalar(value, name)
    if scalar < 0:
        raise ValueError(f"{name} must be nonnegative")
    return scalar


def sample_indices(value, count):
    """Increasing integer indices selecting exact rows of a sampled history."""
    if value is None:
        return tuple(range(count))
    if isinstance(value, np.ndarray):
        if value.ndim != 1:
            raise ValueError("sample_indices must be a one-dimensional integer sequence")
    elif not isinstance(value, Sequence):
        raise ValueError("sample_indices must be a one-dimensional integer sequence")
    if not len(value) or any(isinstance(i, (bool, np.bool_))
                             or not isinstance(i, (int, np.integer)) for i in value):
        raise ValueError("sample_indices must contain one or more integer indices")
    indices = tuple(int(i) for i in value)
    if indices[0] < 0 or indices[-1] >= count or any(a >= b for a, b in itertools.pairwise(indices)):
        raise ValueError("sample_indices must be strictly increasing and within the history")
    return indices


def uniform_step(t, reason=""):
    """The step of the increasing instants ``t`` (S+1,), S >= 1: t[1] - t[0]; refuses a grid that is not uniform.

    Steps equal to 1e-12 of the first pass. Beyond that only the rounding of the instants passes: every step within
    4 eps max|t| of the mean step, and within 1e-9 of a step. ``reason`` ends the message."""
    dt = np.diff(t)
    if np.max(np.abs(dt - dt[0])) > 1e-12*dt[0]:
        mean = (t[-1] - t[0])/len(dt)
        if not np.max(np.abs(dt - mean)) <= min(4*np.finfo(float).eps*np.max(np.abs(t)), 1e-9*mean):
            raise ValueError("time must be uniformly spaced (to the rounding of its instants and 1e-9 of a step)"
                             + reason)
    return float(dt[0])


def readonly_copy(value):
    """A read-only copy, for values handed to user callbacks."""
    out = np.array(value, copy=True)
    out.flags.writeable = False
    return out


def real_scalar(value, name):
    """``real_array(value, name)`` that must be 0-d, as a float."""
    a = real_array(value, name)
    if a.shape != ():
        raise ValueError(f"{name} must be scalar")
    return float(a)


def positive_real(value, name):
    """A finite positive Python or NumPy number as float; booleans and arrays are rejected.

    A JAX or PyTorch value raises TypeError (``refuse_live``), anything else ValueError.
    """
    refuse_live(value, name)
    if (isinstance(value, (bool, np.bool_))
            or not isinstance(value, (int, float, np.integer, np.floating))):
        raise ValueError(f"{name} must be a finite positive number")
    try:
        value = float(value)
    except (OverflowError, ValueError):
        raise ValueError(f"{name} must be a finite positive number") from None
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be a finite positive number")
    return value


def positive_integer(value, name):
    """A positive Python or NumPy integer as int; booleans are rejected."""
    if (isinstance(value, (bool, np.bool_))
            or not isinstance(value, (int, np.integer)) or value <= 0):
        raise ValueError(f"{name} must be a positive integer")
    return int(value)


def triple(values, name, validate):
    """Three values, each checked by ``validate(value, f"{name}[i]")``, as a tuple."""
    try:
        values = tuple(values)
    except TypeError:
        raise ValueError(f"{name} must contain three values") from None
    if len(values) != 3:
        raise ValueError(f"{name} must contain three values")
    return tuple(validate(value, f"{name}[{i}]") for i, value in enumerate(values))


def one_of(value, options, name):
    """``value`` if it is one of ``options``; otherwise ValueError naming them."""
    if value not in options:
        raise ValueError(f"{name} must be " + " or ".join(repr(o) for o in options))
    return value


def require_finite(value, message):
    """Raise ValueError(message) unless every number of ``value`` (any library) is finite."""
    if not np.all(np.isfinite(to_numpy(value))):
        raise ValueError(message)
