# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.transient_navier_stokes3d: W2, the time orders registered before results (2026-12-15).

The time-dependent Beltrami flow TB of test_transient_navier_stokes3d.py on a fixed mesh (n = 4) with dt = T/4,
T/8, ..., T/64: the differences d_k = ||u_dt - u_dt/2|| of successive halvings at T (relative L2 by the
Duffy rule of the 3D Stokes tests, velocity and pressure), whose spatial error cancels; registered gate: the last
order log2(d_k / d_k+1) >= 1.8 for velocity and pressure. The errors against the exact solution are reported.
"""
from types import SimpleNamespace

import numpy as np

import test_stokes3d as cases
import test_transient_navier_stokes3d as tb

LEVELS = (4, 8, 16, 32, 64)


def _difference(coarse, fine):
    """Relative L2 norms (Duffy rule) of the velocity and pressure differences at T, against the fine solution."""
    a = SimpleNamespace(mesh=coarse.mesh, velocity=coarse.velocity[-1] - fine.velocity[-1],
                        pressure=coarse.pressure[-1] - fine.pressure[-1])
    b = SimpleNamespace(mesh=fine.mesh, velocity=fine.velocity[-1], pressure=fine.pressure[-1])
    zero_u = lambda x: np.zeros((len(x), 3))                                   # noqa: E731
    zero_g = lambda x: np.zeros((len(x), 3, 3))                                # noqa: E731
    zero_p = lambda x: np.zeros(len(x))                                        # noqa: E731
    (du, _, dp), _ = cases.errors(a, zero_u, zero_g, zero_p)
    (nu, _, np_), _ = cases.errors(b, zero_u, zero_g, zero_p)
    return du/nu, dp/np_


def test_w2_time_orders_by_differences_of_halvings(record_property):
    results = [tb.run_tb(4, steps) for steps in LEVELS]
    assert all(max(r.newton_residuals) <= 1e-10 for r in results)
    differences = np.array([_difference(a, b) for a, b in zip(results[:-1], results[1:])])
    rates = np.log2(differences[:-1]/differences[1:])
    exact = [tb.tb_errors(r) for r in results]
    record_property("w2", {"steps": LEVELS, "differences": differences.tolist(), "rates": rates.tolist(),
                           "errors_against_exact (reported only)": exact})
    assert rates[-1, 0] >= 1.8 and rates[-1, 1] >= 1.8, rates
