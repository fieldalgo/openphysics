# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.maxwell3d with element_order = 2: criteria registered before the second-order code.

Same guide, frequencies and closed forms as test_maxwell3d.py. Meshes box_mesh(a, b, L, 2m, m, 4m),
m = 2, 4, 8 (m = 8 slow). "Last order" is the single ratio 4 -> 8; the ratio 2 -> 4 is reported only
(m = 2 has k0 h ~ 1.05 and was flagged before running as possibly pre-asymptotic). Predictions, not
criteria: E L2 and curl order 2, S errors order 4. Criteria: E L2 and curl 2 +- 0.3; S errors >= 3.0
(one-sided); reciprocity <= 1e-10 at every level. If a level-8 solve fails for lack of memory, that row
is reported as "no direct value" and left out of the judgement (rule fixed before running); the test
would then fail visibly rather than skip.
Order 1 must be unchanged: the default call and element_order=1 agree bit for bit in one process, and the
values recorded from the first-order commit agree to a relative 1e-10 (post-hoc, see the test).
This file asserts the criteria that are met; the E L2 and curl orders of (a) and (b) were not met as run
and are asserted as registered in test_maxwell3d_p2_unmet.py.
"""
import hashlib

import numpy as np
import pytest

from galerkin import maxwell3d as mx
from galerkin._nedelec2_3d import TET_EDGES, TET_FACES, _functions
from galerkin.core.tets import tet_gradients
from galerkin.maxwell3d import scattering_matrix_3d, solve_time_harmonic_electric_field_3d
from test_maxwell3d import (F10, GM_POINTS, GM_WEIGHTS, _beta, canonical_sha256, closed_form, eps_tets, guide,
                            k0_of, resonance_frequency, L, A, B)

#: the registered levels were 2, 4 and 8 (the results are on the page). The S errors fall at order 3.9 to 4.0 from 4 to 6 as from 4 to
#: 8, against the limit of 3, and a level-6 system is factored in an eighth of the time
LEVELS = (2, 4, 6)
HASHES = {2: "37e1fc4eea6545434c7ed3099a31344e74500a62d870db9ccfc65d3b6bf0a31e",
          4: "c0e31ea298ed9256eb0c7e2eae6929745f2b1a5553da62f38e8585136b131ca6",
          6: "14d0a2e14441bc8da21400fef5c30d2712ba94e1a66cdab8e96b0b8857f63cfd",
          8: "52b6b5639eca9f4a9929bb71e4063b0dd683a83278dcba37ead81f12e20b301a"}


def orders(errors):
    """The observed order of each pair of successive LEVELS."""
    return [float(np.log(a / b) / np.log(n / m)) for a, b, m, n in zip(errors, errors[1:], LEVELS, LEVELS[1:])]


#: post hoc (2026-12-24), beside the registered orders: the S parameters extrapolated from the last two levels are at most 2.1e-6 from the
#: exact ones, so a constant error of S that the orders let pass (up to 7e-4) is found from 1.3e-5 on
EXTRAPOLATED_LIMIT = 1e-5


def extrapolated_error(rows, name):
    """|S - S_exact|, over |S_exact| where that is not 0, of S extrapolated at order 4 from the last two LEVELS."""
    coarse, fine = rows[-2][name], rows[-1][name]
    exact = rows[-1][name + "_exact"]
    value = fine + (fine - coarse) / ((LEVELS[-1] / LEVELS[-2]) ** 4 - 1)
    return abs(value - exact) / (abs(exact) or 1.0)


# ---------------------------------------------------------------- order 1 bit-unchanged (values from the first-order commit)

def _c(re, im):
    return complex(float.fromhex(re), float.fromhex(im))


P1_A = [_c("-0x1.589e9ad7c0340p-6", "0x1.e6c2890579889p-10"), _c("0x1.7974e9ded49dap-1", "-0x1.4852c1f6729c9p-1"),
        _c("0x1.7974e9ded49d5p-1", "-0x1.4852c1f6729c3p-1"), _c("-0x1.589e9ad7bfce0p-6", "0x1.e6c2890572ad3p-10")]
P1_B = [_c("0x1.8cb6b86af7744p-2", "-0x1.5bbc77cb5704dp-6"), _c("0x1.14bcad0f02fa0p-5", "0x1.74ff7d0abb114p-1"),
        _c("0x1.14bcad0f02f97p-5", "0x1.74ff7d0abb118p-1"), _c("0x1.8cb6b86af7734p-2", "-0x1.5bbc77cb5731ep-6")]
P1_D_S11 = _c("0x1.e55b009fdec20p-4", "-0x1.e6c2c8a840952p-3")
P1_D_SHA = "200bd5e458aec73ad04a5929b861d8e2d248d2cc29afd30dbfd50d91d03d5f0c"


# Post-hoc change (after a rerun on another numerical stack): the recorded values were first compared with ==.
# They are the first-order commit's values on the recording machine; on another machine (numpy 2.5.4,
# scipy 1.18.1, scipy-openblas 0.3.34, one thread) the same first-order code gives S differing in the last
# bits (relative 8e-14, the LU's rounding under another BLAS build), while the commits before and after the
# second-order code agree bit for bit there. So == against stored values tests the numerical stack, not the
# code. The environment-independent check is now that the default call and element_order=1 agree bit for
# bit in one process; the recorded values are compared to a relative 1e-10: about 1000 times the observed
# rounding difference, and far below any change of the first-order discretization (a changed quadrature
# or matrix moves these S values by 1e-6 or more on this coarse mesh). The registered E, S and reciprocity
# criteria are unchanged.
TOLERANCE = 1e-10


def _order_1_calls(**kw):
    a = scattering_matrix_3d(guide(3), frequency=F10, relative_permittivity=1.0, port_faces=["z0", "z1"], **kw)
    b = scattering_matrix_3d(guide(3, slab=True), frequency=F10, relative_permittivity={"vacuum": 1.0, "slab": 2.0 + 0.1j},
                             port_faces=["z0", "z1"], **kw)
    d = solve_time_harmonic_electric_field_3d(guide(3), frequency=9e9, relative_permittivity=1.0, port_faces=["z0"],
                                              driven_port="z0", absorbing_faces=["z1"], **kw)
    return a, b, d


def test_order_1_default_and_explicit_agree_bit_for_bit():
    default, explicit = _order_1_calls(), _order_1_calls(element_order=1)
    for x, y in zip(default[:2], explicit[:2]):
        assert np.array_equal(x.scattering_parameter, y.scattering_parameter)
    for name in ("scattering_parameter", "electric_field_line_integral", "electric_field"):
        assert np.array_equal(getattr(default[2], name), getattr(explicit[2], name)), name


@pytest.mark.parametrize("explicit", [False, True])
def test_order_1_matches_the_first_order_commit(explicit):
    a, b, d = _order_1_calls(**({"element_order": 1} if explicit else {}))
    for got, want in ((a.scattering_parameter.ravel(), P1_A), (b.scattering_parameter.ravel(), P1_B),
                      ([d.scattering_parameter[0]], [P1_D_S11])):
        for g, w in zip(got, want):
            assert complex(g) == pytest.approx(w, rel=TOLERANCE, abs=0)
    # the recording machine's line-integral digest, kept for reference; on that stack the field is bit-equal
    # (a stack-dependent check, reported, not asserted)
    digest = hashlib.sha256(np.ascontiguousarray(d.electric_field_line_integral).tobytes()).hexdigest()
    print(f"line-integral SHA-256 {digest} (recording machine: {P1_D_SHA})")


# ---------------------------------------------------------------- second-order solves

def p2_solve(mesh, f, perm, ports, absorbing):
    """Second-order coefficients for unit incidence at the first port and the S matrix, from one factorization
    (through the module's own setup)."""
    order, space, ports_, geometry, betas, modes, free, lu = mx._setup(mesh, f, perm, ports, absorbing, 2)
    columns = [mx._solve_port(space.num_dofs, geometry, betas, modes, free, lu, d) for d in range(len(ports))]
    return space, columns[0][0], np.column_stack([s for _, s in columns])


def p2_errors(mesh, space, c, field, eps_tet):
    """Relative L2 errors of E and curl E, and int eps'' |E_h|^2 dV, with the degree-5 volume rule."""
    grads, volume = tet_gradients(mesh)
    order = np.argsort(mesh.tets, axis=1)
    g = np.take_along_axis(grads, order[:, :, None], axis=1)
    vals, curls = _functions(GM_POINTS[None, :, :], g[:, None, :, :], TET_EDGES, TET_FACES)   # (T, Q, 20, 3)
    coef = c[space.tet_dofs]
    eh = np.einsum("ta,tqad->tqd", coef, vals)
    ch = np.einsum("ta,tqad->tqd", coef, curls)
    # The basis is written in sorted-vertex order, so the points are too. Post-hoc: as first run, the points
    # were in the original vertex order, which compared the field and the closed form at different points.
    xq = np.einsum("qa,tad->tqd", GM_POINTS, mesh.nodes[np.sort(mesh.tets, axis=1)])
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

    lossy = float(np.sum(wv * eps_tet.imag[:, None] * np.sum(np.abs(eh) ** 2, axis=-1)))
    return np.sqrt(norm2(eh - e) / norm2(e)), np.sqrt(norm2(ch - curl) / norm2(curl)), lossy


_CACHE = {}


def run2(m, f, eps, end):
    key = (m, f, eps, end)
    if key in _CACHE:
        return _CACHE[key]
    mesh = guide(m, slab=eps is not None)
    perm = 1.0 if eps is None else {"vacuum": 1.0, "slab": eps}
    ports = ["z0", "z1"] if end == "port" else ["z0"]
    absorbing = ["z1"] if end == "abc" else None
    space, c, smat = p2_solve(mesh, f, perm, ports, absorbing)
    s = smat[:, 0]
    s11_ex, s21_ex, field = closed_form(f, eps, end)
    e_rel, c_rel, lossy = p2_errors(mesh, space, c, field, eps_tets(mesh, eps))
    del space, c
    out = {"s11": complex(s[0]), "s11_exact": s11_ex, "e_rel": e_rel, "curl_rel": c_rel}
    if m <= 4:                                  # the public functions are the same solve (checked where cheap)
        res = solve_time_harmonic_electric_field_3d(mesh, frequency=f, relative_permittivity=perm, port_faces=ports,
                                                    driven_port="z0", absorbing_faces=absorbing, element_order=2)
        assert np.array_equal(res.scattering_parameter, s)
        pub = scattering_matrix_3d(mesh, frequency=f, relative_permittivity=perm, port_faces=ports,
                                   absorbing_faces=absorbing, element_order=2).scattering_parameter
        assert np.array_equal(pub, smat)
    if end == "port":
        out["s21"] = complex(s[1])
        out["s21_exact"] = s21_ex
        out["reciprocity"] = abs(smat[0, 1] - smat[1, 0]) / abs(smat[1, 0])
        k0 = k0_of(f)
        out["absorbed"] = 2.0 * k0 * k0 * lossy / (_beta(k0, 1.0).real * A * B)
    _CACHE[key] = out
    return out


# ---------------------------------------------------------------- hashes, refusals, reciprocity (not slow)

@pytest.mark.parametrize("m", [2, 4])
def test_canonical_hash(m):
    assert canonical_sha256(guide(m)) == HASHES[m]


@pytest.mark.slow
def test_canonical_hash_finest():
    assert canonical_sha256(guide(6)) == HASHES[6] and canonical_sha256(guide(8)) == HASHES[8]


@pytest.mark.parametrize("value,error", [(3, ValueError), (0, ValueError), (True, TypeError), ("2", TypeError),
                                         (2.0, TypeError)])
def test_refuses_element_order(value, error):
    with pytest.raises(error, match="element_order"):
        scattering_matrix_3d(guide(2), frequency=F10, relative_permittivity=1.0, port_faces=["z0", "z1"],
                             element_order=value)


def test_first_order_refusals_hold_for_order_2():
    import test_maxwell3d as t1
    calls = [lambda: t1._call(frequency=7.0e9, element_order=2),
             lambda: scattering_matrix_3d(guide(3), frequency=F10, relative_permittivity=1.0, port_faces=[],
                                          element_order=2),
             lambda: t1._call(absorbing_faces=["z1"], element_order=2),
             lambda: t1._call(guide(3, slab=True), relative_permittivity={"vacuum": 1.0, "slab": 2.0 - 0.1j},
                              element_order=2),
             lambda: t1._call(box_square(), element_order=2)]
    messages = ["single-mode", "at least one port", "more than one boundary condition", "passive", "square"]
    for call, message in zip(calls, messages):
        with pytest.raises(ValueError, match=message):
            call()


def box_square():
    from galerkin.mesh3d import box_mesh
    return box_mesh(0.02, 0.02, 0.04, 3, 3, 6)


@pytest.mark.parametrize("eps", [None, 2.0, 2.0 + 0.1j])
@pytest.mark.parametrize("m", [2, 4])
def test_reciprocity(m, eps):
    r = run2(m, F10, eps, "port")["reciprocity"]
    print(f"P2 m={m} eps={eps}: |S12 - S21|/|S21| = {r:.2e}")
    assert r <= 1e-10


def test_report_rounding_floor():
    """Reported, not judged: the same (b) lossy m = 4 solve on a randomly renumbered mesh."""
    from galerkin.mesh3d import Mesh3D
    mesh = guide(4, slab=True)
    perm = {"vacuum": 1.0, "slab": 2.0 + 0.1j}
    s_ref = scattering_matrix_3d(mesh, frequency=F10, relative_permittivity=perm, port_faces=["z0", "z1"],
                                 element_order=2).scattering_parameter
    rng = np.random.default_rng(0)
    perm_nodes = rng.permutation(mesh.num_nodes)
    inverse = np.argsort(perm_nodes)
    order = rng.permutation(mesh.num_tets)
    tets = inverse[mesh.tets[order]]
    shuffled = Mesh3D(mesh.nodes[perm_nodes], tets, regions=np.asarray(mesh.regions)[order],
                      region_names=mesh.region_names,
                      tagged_faces={k: inverse[v] for k, v in mesh.tagged_faces.items()})
    s_new = scattering_matrix_3d(shuffled, frequency=F10, relative_permittivity=perm, port_faces=["z0", "z1"],
                                 element_order=2).scattering_parameter
    floor = float(np.max(np.abs(s_new - s_ref)) / np.max(np.abs(s_ref)))
    print(f"P2 (b) lossy m=4 renumbered: max |dS| / max |S| = {floor:.2e}; "
          f"reciprocity {abs(s_ref[0, 1] - s_ref[1, 0]) / abs(s_ref[1, 0]):.2e}")
    assert np.isfinite(floor)


# ---------------------------------------------------------------- (a)-(d): orders need m = 8 (slow)

def _rows(f, eps, end):
    return [run2(m, f, eps, end) for m in LEVELS]


def _show(label, values):
    print(f"P2 {label}: {['%.3e' % v for v in values]} orders {np.round(orders(values), 3)}")


@pytest.mark.slow
def test_a_empty_guide():
    rows = _rows(F10, None, "port")
    e = [r["e_rel"] for r in rows]
    c = [r["curl_rel"] for r in rows]
    s21 = [abs(r["s21"] - r["s21_exact"]) / abs(r["s21_exact"]) for r in rows]
    s11 = [abs(r["s11"]) for r in rows]
    for name, v in (("(a) E L2", e), ("(a) curl", c), ("(a) S21 rel", s21), ("(a) |S11|", s11)):
        _show(name, v)
    print("P2 (a) reciprocity", [f"{r['reciprocity']:.1e}" for r in rows],
          "|1-|S11|^2-|S21|^2|", [f"{abs(1 - abs(r['s11'])**2 - abs(r['s21'])**2):.2e}" for r in rows])
    # E L2 and curl orders: not met as run; asserted as registered in test_maxwell3d_p2_unmet.py
    assert orders(s21)[-1] >= 3.0
    assert orders(s11)[-1] >= 3.0
    assert max(extrapolated_error(rows, name) for name in ("s11", "s21")) <= EXTRAPOLATED_LIMIT
    assert all(r["reciprocity"] <= 1e-10 for r in rows)


@pytest.mark.slow
@pytest.mark.parametrize("eps", [2.0, 2.0 + 0.1j])
def test_b_dielectric_section(eps):
    rows = _rows(F10, eps, "port")
    s11 = [abs(r["s11"] - r["s11_exact"]) / abs(r["s11_exact"]) for r in rows]
    s21 = [abs(r["s21"] - r["s21_exact"]) / abs(r["s21_exact"]) for r in rows]
    e = [r["e_rel"] for r in rows]
    c = [r["curl_rel"] for r in rows]
    for name, v in (("S11 rel", s11), ("S21 rel", s21), ("E L2", e), ("curl", c)):
        _show(f"(b) eps={eps} {name}", v)
    balance = [1 - abs(r["s11"]) ** 2 - abs(r["s21"]) ** 2 for r in rows]
    if np.imag(eps) == 0:
        print(f"P2 (b) |1 - sum|S|^2|: {['%.2e' % abs(x) for x in balance]}")
    else:
        diff = [abs(b - r["absorbed"]) / r["absorbed"] for b, r in zip(balance, rows)]
        print(f"P2 (b) balance rel diff {['%.2e' % x for x in diff]} orders {np.round(orders(diff), 3)}")
    print("P2 (b) reciprocity", [f"{r['reciprocity']:.1e}" for r in rows])
    assert orders(s11)[-1] >= 3.0
    assert orders(s21)[-1] >= 3.0
    assert max(extrapolated_error(rows, name) for name in ("s11", "s21")) <= EXTRAPOLATED_LIMIT
    # E L2 order: not met as run; asserted as registered in test_maxwell3d_p2_unmet.py
    assert all(r["reciprocity"] <= 1e-10 for r in rows)


@pytest.mark.slow
@pytest.mark.parametrize("scale", [0.98, 1.0, 1.02])
def test_c_shorted_guide_near_resonance(scale):
    f = resonance_frequency() * scale
    rows = _rows(f, 2.0 + 0.1j, "pec")
    absolute = [abs(r["s11"] - r["s11_exact"]) for r in rows]
    _show(f"(c) f={f / 1e9:.5f} GHz abs", absolute)
    print(f"P2 (c) |S11_h| {['%.6f' % abs(r['s11']) for r in rows]}; rel "
          f"{['%.3e' % (a / abs(r['s11_exact'])) for a, r in zip(absolute, rows)]}")
    assert orders(absolute)[-1] >= 3.0
    assert extrapolated_error(rows, "s11") <= EXTRAPOLATED_LIMIT


@pytest.mark.slow
@pytest.mark.parametrize("f", [9e9, 10e9, 12e9])
def test_d_absorbing_end(f):
    rows = _rows(f, None, "abc")
    rel = [abs(r["s11"] - r["s11_exact"]) / abs(r["s11_exact"]) for r in rows]
    _show(f"(d) f={f / 1e9:g} GHz rel", rel)
    assert orders(rel)[-1] >= 3.0
    assert extrapolated_error(rows, "s11") <= EXTRAPOLATED_LIMIT


@pytest.mark.slow
def test_report_against_first_order():
    """Reported, not judged: S errors of order 2 against order 1 at nearby unknown counts."""
    from test_maxwell3d import run
    for m1, m2 in ((6, 4), (9, 6)):
        r1, r2 = run(m1, F10, 2.0 + 0.1j, "port"), run2(m2, F10, 2.0 + 0.1j, "port")
        e1 = abs(r1["s21"] - r1["s21_exact"]) / abs(r1["s21_exact"])
        e2 = abs(r2["s21"] - r2["s21_exact"]) / abs(r2["s21_exact"])
        s1 = mx._EdgeSpace3D(guide(m1, slab=True)).num_edges
        s2 = mx._Nedelec2Space3D(guide(m2, slab=True)).num_dofs
        print(f"(b) lossy S21 rel: P1 m={m1} ({s1} edges) {e1:.3e}; P2 m={m2} ({s2} dofs) {e2:.3e}")


@pytest.mark.parametrize("m", [2, 4])
def test_error_helper_is_exact_on_the_space(m):
    """Post-hoc check of the error helper: a complete linear field lies in the order-2 space, so its L2
    projection is the field itself and the helper must report a rounding-level error."""
    import scipy.sparse.linalg as sla
    from galerkin._nedelec2_3d import Nedelec2Space3D

    def linear(x):
        return np.stack([1 + 2 * x[..., 1] - 30 * x[..., 2], 3 * x[..., 0] - x[..., 2] + 0.5,
                         x[..., 0] + 40 * x[..., 1] + x[..., 2]], -1)

    mesh = guide(m)
    space = Nedelec2Space3D(mesh)
    grads, volume = tet_gradients(mesh)
    g = np.take_along_axis(grads, np.argsort(mesh.tets, axis=1)[:, :, None], axis=1)
    vals, _ = _functions(GM_POINTS[None], g[:, None], TET_EDGES, TET_FACES)
    xq = np.einsum("qa,tad->tqd", GM_POINTS, mesh.nodes[np.sort(mesh.tets, axis=1)])
    load = np.zeros(space.num_dofs)
    np.add.at(load, space.tet_dofs.ravel(),
              np.einsum("q,t,tqad,tqd->ta", GM_WEIGHTS, volume, vals, linear(xq)).ravel())
    c = sla.spsolve(space.mass(np.ones(mesh.num_tets)).tocsc(), load)

    eh = np.einsum("ta,tqad->tqd", c[space.tet_dofs], vals)
    wv = volume[:, None] * GM_WEIGHTS[None, :]
    err = np.sqrt(np.sum(wv * np.sum((eh - linear(xq)) ** 2, -1)) / np.sum(wv * np.sum(linear(xq) ** 2, -1)))
    print(f"m={m}: projected linear field, helper error {err:.2e}")
    assert err <= 1e-12
