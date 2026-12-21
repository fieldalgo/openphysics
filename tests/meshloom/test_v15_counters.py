# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""V15 of the pre-registered 3D plan in CI: boundary recovery's work counters may not exceed twice the value
measured in the pull request that introduced them (PR #205, ``benchmarks/benchmark_recovery.py``), and a counter
that was 0 stays 0. The counters are deterministic counts; the cases and their counting are in ``recovery_cases.py``
next to this file, which the benchmark also uses, so that the installed-package run (which copies ``tests/`` only)
has them. The Delaunay kernel's counters on 10^6 points (PR #162)
take too long for CI and are measured outside it (``benchmarks/benchmark_delaunay.py``)."""
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from recovery_cases import counters  # noqa: E402

#: PR #205's first values (V15 references): Steiner points per segment, exact-stage calls per inserted vertex, walk
#: steps per inserted vertex, insertions per output vertex
REFERENCE = {
    "C3": dict(steiner_per_segment=0.0, exact_calls_per_vertex=8.1, walk_steps_per_vertex=1.8,
               insertions_per_output_vertex=1.0),
    "C1-geodesic-h0.1": dict(steiner_per_segment=0.0, exact_calls_per_vertex=16.9, walk_steps_per_vertex=6.9,
                             insertions_per_output_vertex=1.0),
}


@pytest.mark.parametrize("case", sorted(REFERENCE))
def test_v15_recovery_counters_within_twice_their_first_values(case):
    measured = counters(case)
    for name, first in REFERENCE[case].items():
        value = measured[name]
        if first == 0:
            assert value == 0, (case, name, value)
        else:
            assert value <= 2 * first, (case, name, value, first)
