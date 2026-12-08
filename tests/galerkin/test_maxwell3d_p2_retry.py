# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""element_order = 2 E L2 and curl orders, retry on cases not seen before (registered before running).

9 GHz (k0 = 188.63 rad/m, beta = 104.43 rad/m); (a') the empty guide and (b') the lossy block
(eps_r 2.0 + 0.1i, centroid z in (0.01, 0.03)), ports z0 (driven) and z1; order 2 on box_mesh(a, b, L,
2m, m, 4m) with m = 3, 6, a level pair not used for order 2 before; order = the single ratio 3 -> 6 (m = 3
has k0 h ~ 0.63 and was flagged before running as possibly pre-asymptotic). Measured with the corrected
error helper. Thresholds of the first registration: (a') E L2 and curl 2 +- 0.3; (b') E L2 2 +- 0.3, curl
reported. Three injections must each be caught (their criterion fails) before the real criterion is
asserted: the as-run point pairing, beta -> 1.01 beta in the closed form, and the coefficients times
(1 + 5e-2 r), r uniform in [-1, 1], seed 0. The result is this retry's; it does not change the first
registration's verdict.
"""
import numpy as np
import pytest

import test_maxwell3d as t1
from galerkin._nedelec2_3d import TET_EDGES, TET_FACES, _functions
from galerkin.core.tets import tet_gradients
from test_maxwell3d import A, GM_POINTS, GM_WEIGHTS
from test_maxwell3d import canonical_sha256, closed_form, eps_tets, guide, orders
from test_maxwell3d_p2 import p2_errors, p2_solve
from test_maxwell3d_p2 import test_error_helper_is_exact_on_the_space as _helper_check

F9 = 9e9
LEVELS = (3, 6)
HASHES = {3: "b9f842ce29815049be614d9ea6626dffa4c3cc908c5562004d03fd6ae8bfe477",
          6: "14d0a2e14441bc8da21400fef5c30d2712ba94e1a66cdab8e96b0b8857f63cfd"}


def errors_as_run(mesh, space, c, field):
    """Injection 1, the error helper as first run: basis in sorted-vertex order, points in the original order."""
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


def shifted_closed_form(eps, factor):
    """The closed form with every beta multiplied by ``factor`` (injection 2)."""
    original = t1._beta
    t1._beta = lambda k0, e: factor * original(k0, e)
    try:
        return closed_form(F9, eps, "port")[2]
    finally:
        t1._beta = original


def measure(eps):
    """Per level: corrected errors, the three injections, and S, from one solve per level."""
    rows = []
    for m in LEVELS:
        mesh = guide(m, slab=eps is not None)
        assert canonical_sha256(mesh) == HASHES[m]                    # before the solve
        perm = 1.0 if eps is None else {"vacuum": 1.0, "slab": eps}
        space, c, smat = p2_solve(mesh, F9, perm, ["z0", "z1"], None)
        s11_ex, s21_ex, field = closed_form(F9, eps, "port")
        e, cr, _ = p2_errors(mesh, space, c, field, eps_tets(mesh, eps))
        inj1 = errors_as_run(mesh, space, c, field)[0]
        inj2 = p2_errors(mesh, space, c, shifted_closed_form(eps, 1.01), eps_tets(mesh, eps))[0]
        r = np.random.default_rng(0).uniform(-1.0, 1.0, c.shape)
        inj3 = p2_errors(mesh, space, c * (1.0 + 5e-2 * r), field, eps_tets(mesh, eps))[0]
        rows.append({"e": e, "curl": cr, "inj1": inj1, "inj2": inj2, "inj3": inj3,
                     "s11": abs(smat[0, 0] - s11_ex) / max(abs(s11_ex), 1e-300),
                     "s21": abs(smat[1, 0] - s21_ex) / abs(s21_ex),
                     "reciprocity": abs(smat[0, 1] - smat[1, 0]) / abs(smat[1, 0])})
    return rows


def test_helper_check_on_m3():
    _helper_check(3)


@pytest.mark.parametrize("eps", [None, 2.0 + 0.1j], ids=["a_empty", "b_lossy"])
def test_retry_e_l2_and_curl_orders(eps):
    rows = measure(eps)
    for key in ("e", "curl", "inj1", "inj2", "inj3", "s11", "s21"):
        values = [row[key] for row in rows]
        print(f"retry eps={eps} {key}: {['%.3e' % v for v in values]} order {np.round(orders(values), 3)}")
    print(f"retry eps={eps} reciprocity: {['%.1e' % row['reciprocity'] for row in rows]}")
    for key in ("inj1", "inj2", "inj3"):                    # every injection must be caught first
        assert abs(orders([row[key] for row in rows])[-1] - 2.0) > 0.3, key
    assert abs(orders([row["e"] for row in rows])[-1] - 2.0) <= 0.3
    if eps is None:                                         # (a') registers curl too; (b') reports it
        assert abs(orders([row["curl"] for row in rows])[-1] - 2.0) <= 0.3
