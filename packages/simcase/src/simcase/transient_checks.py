# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Checks a transient 3D result passes before it is returned, shared by the transient 3D kinds.

``check_transient_result`` refuses a solved temperature history that is not physical:

1. a temperature that is not finite (NaN or infinite): ``E-CONTRACT`` at ``physics.<name>``;
2. a temperature at or below 0 K: ``E-TEMPERATURE-NONPOSITIVE`` at ``physics.<name>``.

Backward Euler is unconditionally stable, but one interval far longer than the time the body takes to
store heat loses the digits of the temperature level when nothing holds it (no fixed temperature, no
convection): an insulated bar heated by a flux for one interval of 1e15 s came back near -3.8e15 K.
The checks catch the result once it is not physical. They do not measure accuracy.
"""

from __future__ import annotations

import numpy as np

from .diagnostics import DocumentError

__all__ = ["check_transient_result"]


def _g(value) -> str:
    return format(float(value), ".6g")


def _where(time, positions, k, node) -> str:
    x, y, z = (_g(v) for v in np.asarray(positions, dtype=float)[node])
    return f"t = {_g(time[k])} s, at ({x}, {y}, {z}) m"


def check_transient_result(name: str, time, temperature, positions) -> None:
    """Refuse a temperature history ``temperature`` (K, shape (S, N)) at times ``time`` (s, shape (S,)) on
    nodes at ``positions`` (m, shape (N, 3)) of the physics entry ``name``: first any value that is not
    finite, then any value at or below 0 K (the lowest one is named). Returns None otherwise."""
    T = np.asarray(temperature, dtype=float)
    time = np.asarray(time, dtype=float)
    bad = ~np.isfinite(T)
    if bad.any():
        k, node = (int(i) for i in np.argwhere(bad)[0])
        path = f"physics.{name}"
        raise DocumentError(f"{path}: the solved temperature is not finite at {_where(time, positions, k, node)}; "
                            "use shorter intervals between study times or check the inputs.",
                            path=path, code="E-CONTRACT")
    k, node = np.unravel_index(int(np.argmin(T)), T.shape)
    if T[k, node] <= 0.0:
        raise DocumentError(f"the solved temperature falls to {_g(T[k, node])} K at "
                            f"{_where(time, positions, int(k), int(node))}; check the heat leaving the body; "
                            "with no heat sink, use shorter intervals between study times.",
                            path=f"physics.{name}", code="E-TEMPERATURE-NONPOSITIVE")
