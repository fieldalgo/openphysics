# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""element_order = 2 criteria not met as run, kept apart so they can be kept or removed.

Registered: E L2 and curl relative errors of case (a) and the E L2 relative error of case (b), last order (m = 4 -> 8) 2 +- 0.3.
As run, the error helper evaluated the second-order basis at barycentric points in sorted-vertex order
but placed the physical points in the original vertex order, so field and closed form were compared at
different points. Measured as run (orders 2 -> 4, 4 -> 8): (a) E L2 1.015, 1.004, curl 1.025, 1.007;
(b) eps 2.0 E L2 1.008, 0.999; eps 2.0 + 0.1i E L2 1.006, 0.998. This file keeps that pairing and the
registered threshold; it fails. The corrected helper (a later post-hoc commit, in test_maxwell3d_p2.py)
is reported there and does not turn these rows into passes. No skip, no xfail.
"""
import numpy as np
import pytest

from galerkin._nedelec2_3d import TET_EDGES, TET_FACES, _functions
from galerkin.core.tets import tet_gradients
from test_maxwell3d import A, F10, GM_POINTS, GM_WEIGHTS, closed_form, guide, orders
from test_maxwell3d_p2 import LEVELS, p2_solve


def errors_as_run(mesh, space, c, field):
    """The error helper as run: basis in sorted-vertex order, points in the original vertex order."""
    grads, volume = tet_gradients(mesh)
    g = np.take_along_axis(grads, np.argsort(mesh.tets, axis=1)[:, :, None], axis=1)
    vals, curls = _functions(GM_POINTS[None, :, :], g[:, None, :, :], TET_EDGES, TET_FACES)
    coef = c[space.tet_dofs]
    eh = np.einsum("ta,tqad->tqd", coef, vals)
    ch = np.einsum("ta,tqad->tqd", coef, curls)
    xq = np.einsum("qa,tad->tqd", GM_POINTS, mesh.nodes[mesh.tets])
    gz, dgz = field(xq[..., 2])
    sx, cx = np.sin(np.pi * xq[..., 0] / A), np.cos(np.pi * xq[..., 0] / A)
    e = np.zeros(eh.shape, dtype=complex)
    e[..., 1] = sx * gz
    curl = np.zeros(eh.shape, dtype=complex)
    curl[..., 0] = -sx * dgz
    curl[..., 2] = (np.pi / A) * cx * gz
    wv = volume[:, None] * GM_WEIGHTS[None, :]

    def norm2(v):
        return float(np.sum(wv * np.sum(np.abs(v) ** 2, axis=-1)))

    return np.sqrt(norm2(eh - e) / norm2(e)), np.sqrt(norm2(ch - curl) / norm2(curl))


@pytest.mark.slow
@pytest.mark.parametrize("eps", [None, 2.0, 2.0 + 0.1j])
def test_e_l2_and_curl_orders_as_registered(eps):
    e, cr = [], []
    for m in LEVELS:
        mesh = guide(m, slab=eps is not None)
        perm = 1.0 if eps is None else {"vacuum": 1.0, "slab": eps}
        space, c, _ = p2_solve(mesh, F10, perm, ["z0", "z1"], None)
        a, b = errors_as_run(mesh, space, c, closed_form(F10, eps, "port")[2])
        e.append(a)
        cr.append(b)
    print(f"as run, eps={eps}: E L2 orders {np.round(orders(e), 3)}, curl orders {np.round(orders(cr), 3)}")
    assert abs(orders(e)[-1] - 2.0) <= 0.3
    if eps is None:                      # (a) registers E L2 and curl; (b) registers E L2 only
        assert abs(orders(cr)[-1] - 2.0) <= 0.3
