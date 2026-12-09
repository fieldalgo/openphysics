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
both libraries (7.4e-14 to 1.14e-13 against 6.4e-14 and 8.0e-14). Only met rows are asserted here; the
missed rows are printed.

As registered (this version, outside the batch): every row is asserted, the four missed rows included.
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

def judge(result):
    for r in result:
        print(json.dumps(r))
    failing = [r["row"] for r in result if not (r["decidable"] and r["passed"])]
    assert not failing, failing                 # as registered: every row asserted


def test_the_live_fields_match_the_refined_reference():
    judge(rows.r3())


def test_the_derivative_pairs_match_the_refined_direct_method():
    judge(rows.r4())
