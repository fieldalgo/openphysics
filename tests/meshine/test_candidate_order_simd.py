# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The default candidate order does not depend on the CPU's SIMD level.

NumPy sorts with the SIMD level the CPU offers, and its quicksort returns equal values in a different
order per level. With the former default ``candidate_order="legacy"`` the half-disc pair below meshed to
1639, 1636 and 1618 nodes with AVX-512, AVX2 only and neither (Linux x86-64, numpy 2.5.4,
2026-12-12); with ``"stable"`` to 1623 nodes, bit for bit the same, at all three. The test meshes it
with the default in a fresh interpreter for every set of NumPy's dispatch targets switched off from the
top (``NPY_DISABLE_CPU_FEATURES``), which on a CPU without dispatch targets is the plain run only.
"""
from __future__ import annotations

import hashlib
import inspect
import os
import subprocess
import sys

import numpy as np

from meshine import Domain, generate

SIZE = 1.0 / 16


def half_discs(size=SIZE):
    """Two half discs of radius 1 sharing the diameter, element size ``size``."""
    th = np.linspace(0.0, np.pi, int(np.ceil(np.pi / size)) + 1)
    upper = [(np.cos(t), np.sin(t)) for t in th] + [(0.0, 0.0)]
    lower = [(np.cos(t), -np.sin(t)) for t in th[::-1]] + [(0.0, 0.0)]
    domain = Domain(size=size)
    domain.add_region("upper", upper)
    domain.add_region("lower", lower)
    return domain


def digest(mesh):
    return hashlib.sha256(np.ascontiguousarray(mesh.triangles, dtype="<i8").tobytes()
                          + np.ascontiguousarray(mesh.nodes, dtype="<f8").tobytes()).hexdigest()


def _disabled_sets():
    """'' and then NumPy's dispatch targets switched off from the highest one down."""
    try:
        from numpy._core._multiarray_umath import __cpu_dispatch__ as targets
    except ImportError:                     # NumPy without the attribute: the plain run only
        targets = []
    targets = list(targets)
    return [" ".join(targets[len(targets) - k:]) for k in range(len(targets) + 1)]


def test_the_default_order_is_stable():
    assert inspect.signature(generate).parameters["candidate_order"].default == "stable"
    assert digest(generate(half_discs())) == digest(generate(half_discs(), candidate_order="stable"))


def test_the_default_mesh_is_the_same_at_every_simd_level():
    here = os.path.dirname(os.path.abspath(__file__))
    code = ("import sys; sys.path[:0] = sys.argv[1:]; import test_candidate_order_simd as t; "
            "m = t.generate(t.half_discs()); print(len(m.nodes), t.digest(m))")
    expected = generate(half_discs())
    seen = {}
    for disabled in _disabled_sets():
        env = dict(os.environ, NPY_DISABLE_CPU_FEATURES=disabled)
        out = subprocess.run([sys.executable, "-c", code, here, *sys.path], capture_output=True, text=True,
                             check=True, encoding="utf-8", env=env).stdout.split()
        seen[disabled or "(none)"] = (int(out[-2]), out[-1])
    assert set(seen.values()) == {(len(expected.nodes), digest(expected))}, seen
