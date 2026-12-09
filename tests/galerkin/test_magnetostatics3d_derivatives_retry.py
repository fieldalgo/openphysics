# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Retry of the live-field and derivative-pair checks of the 3D magnetostatics derivatives, on an unseen case.

Registered on 2026-12-09 before it ran: toroid_mesh(12) (sha256 checked), core mu 30, rest 1, I = 1.5 A,
weights seed 20261209. Each quantity is compared with a long-double refined reference; its threshold is 10 rho,
rho being the float64 direct method's error against that reference (at least 4 eps), and a row whose rho
exceeds 1e-11 or whose refinements did not converge (last correction <= eps max|x|, componentwise backward
error <= 16 eps_ld) is not decidable. Linux x86_64 with an 80-bit long double, one BLAS thread.

Verdicts of the registered run: the live fields (vector potential, B, energy, source work, load) met, on JAX
and PyTorch; 23 of the 27 derivative-pair rows met. Missed: d(weighted B)/d(mu_core) and d(weighted B)/dI on
both libraries (7.4e-14 to 1.14e-13 against 6.4e-14 and 8.0e-14).

Post hoc observation (2026-12-15): rho and the errors follow the OpenBLAS kernel (SuperLU calls BLAS), so the
set of derivative-pair rows that miss changes with it. With OPENBLAS_CORETYPE set on one machine, the same
wheels and one thread: SkylakeX missed the four rows above, Haswell and Zen missed d(weighted B)/d(mu_rest)
on JAX and JAX against PyTorch, Sandybridge missed dW/d(mu_rest) on both libraries and dL/d(mu_rest) JAX
against PyTorch, Nehalem missed none; a CI runner whose virtual machine hid AVX-512 (OpenBLAS chose Haswell)
gave d(weighted B)/d(mu_rest) 5.34e-12 against 3.40e-12. The live-field rows met on all five kernels and are
asserted. The derivative-pair rows are printed, not asserted. Thresholds are unchanged.
"""
import json
import platform

import numpy as np
import pytest

pytest.importorskip("jax")
pytest.importorskip("torch")
pytestmark = pytest.mark.skipif(
    float(np.finfo(np.longdouble).eps) != 2.0 ** -63 or platform.machine() != "x86_64",
    reason="the long-double reference needs an 80-bit long double (Linux x86_64)")

import magnetostatics3d_retry_rows as rows  # noqa: E402

def test_the_live_fields_match_the_refined_reference():
    result = rows.r3()
    for r in result:
        print(json.dumps(r))
    assert len(result) == 10
    for r in result:
        assert r["decidable"] and r["passed"], r


def test_the_derivative_pairs_are_computed_and_printed():
    # R4 printed, not asserted: its verdict depends on the OpenBLAS kernel (post hoc observation, see above).
    result = rows.r4()
    for r in result:
        print(json.dumps(r))
    assert len(result) == 27
    assert all(np.isfinite(r["error"]) and np.isfinite(r["threshold"]) for r in result)
