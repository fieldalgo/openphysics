# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.maxwell3d: driven TE10 rectangular waveguide criteria, registered before the code.

Guide a = 0.02 m (x), b = 0.01 m (y), L = 0.04 m (z); meshes box_mesh(a, b, L, 2m, m, 4m), m = 3, 6, 12
(m = 12 slow). "Last order" is the single ratio m = 6 -> 12; the ratio 3 -> 6 is reported only (m = 3 has
k0 h ~ 0.7 and was flagged before running as possibly pre-asymptotic). Closed forms: E = y sin(pi x/a) g(z)
with g, g' continuous at material planes, beta_i = sqrt(k0^2 eps_i - (pi/a)^2). Every registered criterion
is asserted here; all are met.
"""
import hashlib
from functools import lru_cache
from itertools import product
from math import factorial

import numpy as np
import pytest

from galerkin.core.spaces import EdgeSpace3D
from galerkin.core.tets import tet_gradients
from galerkin.maxwell3d import scattering_matrix_3d, solve_time_harmonic_electric_field_3d
from galerkin.mesh3d import Mesh3D, box_mesh

C0 = 299792458.0
A, B, L = 0.02, 0.01, 0.04
SLAB = (0.01, 0.03)
LEVELS = (3, 6, 12)
LOCAL_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


# ---------------------------------------------------------------- meshes and hashes

def canonical_sha256(mesh):
    """Order-free mesh hash: per tet vertices sorted by (x, y, z), rows sorted, (T, 12) float64 C-order."""
    p = mesh.nodes[mesh.tets]                                   # (T, 4, 3)
    keys = np.lexsort((p[:, :, 2], p[:, :, 1], p[:, :, 0]), axis=1)
    rows = np.take_along_axis(p, keys[:, :, None], axis=1).reshape(-1, 12)
    rows = rows[np.lexsort(rows.T[::-1])]
    return hashlib.sha256(np.ascontiguousarray(rows, dtype=np.float64).tobytes()).hexdigest()


@lru_cache(maxsize=None)
def guide(m, slab=False):
    base = box_mesh(A, B, L, 2 * m, m, 4 * m)
    if not slab:
        return base
    zc = base.nodes[base.tets][:, :, 2].mean(axis=1)
    regions = ((zc > SLAB[0]) & (zc < SLAB[1])).astype(int)
    return Mesh3D(base.nodes, base.tets, regions=regions, region_names=["vacuum", "slab"],
                  tagged_faces=base.tagged_faces)


# ---------------------------------------------------------------- closed forms

def k0_of(f):
    return 2.0 * np.pi * f / C0


def _beta(k0, eps):
    return np.sqrt(complex(k0 * k0 * eps - (np.pi / A) ** 2))


def sections(eps):
    """(z_start, z_end, eps) along the guide; eps = None is the empty guide."""
    if eps is None:
        return [(0.0, L, 1.0)]
    return [(0.0, SLAB[0], 1.0), (SLAB[0], SLAB[1], eps), (SLAB[1], L, 1.0)]


def _back(state, b, d):
    """(g, g') at z -> at z - d for g'' = -b^2 g."""
    g, dg = state
    c, s = np.cos(b * d), np.sin(b * d)
    return g * c - dg * s / b, g * b * s + dg * c


def closed_form(f, eps, end):
    """S11, S21 (end = 'port'; None otherwise) and g, g' as functions of z, for unit incidence at z = 0."""
    k0 = k0_of(f)
    secs = sections(eps)
    b0 = _beta(k0, 1.0)
    end_state = {"port": (1.0 + 0j, 1j * b0), "pec": (0.0 + 0j, 1.0 + 0j), "abc": (1.0 + 0j, 1j * k0)}[end]

    def state_at(z):
        z = np.asarray(z, dtype=float)
        g = np.full(z.shape, end_state[0], dtype=complex)
        dg = np.full(z.shape, end_state[1], dtype=complex)
        pos = np.full(z.shape, L)                  # the state is known at pos, from L down to z
        for z0, z1, e in reversed(secs):
            b = _beta(k0, e)
            target = np.maximum(z, z0)
            d = np.where(pos > target, pos - target, 0.0)   # zero for points above this section
            g, dg = _back((g, dg), b, d)
            pos = pos - d
        return g, dg

    g0, dg0 = state_at(np.array(0.0))
    amp_in = 0.5 * (g0 + dg0 / (1j * b0))
    amp_out = 0.5 * (g0 - dg0 / (1j * b0))
    s11 = complex(amp_out / amp_in)
    s21 = complex(end_state[0] / amp_in) if end == "port" else None

    def field(z):
        g, dg = state_at(z)
        return g / amp_in, dg / amp_in

    return s11, s21, field


# ---------------------------------------------------------------- volume quadrature (Grundmann-Moeller, degree 5)

def _grundmann_moeller(s=2, n=3):
    d = 2 * s + 1
    points, weights = [], []
    for i in range(s + 1):
        den = d + n - 2 * i
        w = (-1) ** i * 2.0 ** (-2 * s) * den ** d / (factorial(i) * factorial(d + n - i))
        for beta in product(range(s - i + 1), repeat=n + 1):
            if sum(beta) != s - i:
                continue
            points.append([(2 * bj + 1) / den for bj in beta])
            weights.append(w * factorial(n))
    return np.array(points), np.array(weights)


GM_POINTS, GM_WEIGHTS = _grundmann_moeller()


def test_volume_rule_is_exact_to_degree_5():
    # int lam^a dV / V = 6 a! / (|a| + 3)!
    for a in product(range(6), repeat=4):
        if sum(a) > 5:
            continue
        exact = 6.0 * np.prod([factorial(k) for k in a]) / factorial(sum(a) + 3)
        got = float(np.sum(GM_WEIGHTS * np.prod(GM_POINTS ** np.array(a), axis=1)))
        assert got == pytest.approx(exact, rel=1e-13, abs=0)


def field_errors(mesh, x, field, k0, eps_tet):
    """Relative L2 errors of E and curl E, and int |E_h|^2 eps'' dV (for the absorbed power)."""
    space = EdgeSpace3D(mesh)
    grads, volume = tet_gradients(mesh)                       # (T, 4, 3), (T,)
    i = np.array([e[0] for e in LOCAL_EDGES])
    j = np.array([e[1] for e in LOCAL_EDGES])
    coef = space.signs * x[space.tet_edges]                   # (T, 6)
    w = (GM_POINTS[None, :, i, None] * grads[:, None, j, :] - GM_POINTS[None, :, j, None] * grads[:, None, i, :])
    eh = np.einsum("te,tqed->tqd", coef, w)                   # (T, Q, 3)
    curl_h = np.einsum("te,ted->td", coef, 2.0 * np.cross(grads[:, i, :], grads[:, j, :]))
    xq = np.einsum("qa,tad->tqd", GM_POINTS, mesh.nodes[mesh.tets])
    g, dg = field(xq[..., 2])
    sx, cx = np.sin(np.pi * xq[..., 0] / A), np.cos(np.pi * xq[..., 0] / A)
    e = np.zeros(eh.shape, dtype=complex)
    e[..., 1] = sx * g
    curl = np.zeros(eh.shape, dtype=complex)
    curl[..., 0] = -sx * dg
    curl[..., 2] = (np.pi / A) * cx * g
    wv = volume[:, None] * GM_WEIGHTS[None, :]

    def norm2(v):
        return float(np.sum(wv * np.sum(np.abs(v) ** 2, axis=-1)))

    e_rel = np.sqrt(norm2(eh - e) / norm2(e))
    c_rel = np.sqrt(norm2(curl_h[:, None, :] - curl) / norm2(curl))
    lossy = float(np.sum(wv * eps_tet.imag[:, None] * np.sum(np.abs(eh) ** 2, axis=-1)))
    return e_rel, c_rel, lossy


def eps_tets(mesh, eps):
    if eps is None:
        return np.ones(mesh.num_tets, dtype=complex)
    return np.where(np.asarray(mesh.regions) == 1, eps, 1.0).astype(complex)


@lru_cache(maxsize=None)
def run(m, f, eps, end):
    """Solve a registered case on level m; returns a dict of the measured quantities."""
    mesh = guide(m, slab=eps is not None)
    perm = 1.0 if eps is None else {"vacuum": 1.0, "slab": eps}
    ports = ["z0", "z1"] if end == "port" else ["z0"]
    absorbing = ["z1"] if end == "abc" else None
    res = solve_time_harmonic_electric_field_3d(mesh, frequency=f, relative_permittivity=perm, port_faces=ports,
                                                driven_port="z0", absorbing_faces=absorbing)
    s11_ex, s21_ex, field = closed_form(f, eps, end)
    e_rel, c_rel, lossy = field_errors(mesh, res.electric_field_line_integral, field, k0_of(f), eps_tets(mesh, eps))
    out = {"s11": complex(res.scattering_parameter[0]), "s11_exact": s11_ex, "e_rel": e_rel, "curl_rel": c_rel}
    if end == "port":
        out["s21"] = complex(res.scattering_parameter[1])
        out["s21_exact"] = s21_ex
        smat = scattering_matrix_3d(mesh, frequency=f, relative_permittivity=perm, port_faces=ports).scattering_parameter
        out["reciprocity"] = abs(smat[0, 1] - smat[1, 0]) / abs(smat[1, 0])
        out["S"] = smat
        k0 = k0_of(f)
        beta = _beta(k0, 1.0).real
        out["absorbed"] = 2.0 * k0 * k0 * lossy / (beta * A * B)
    return out


def orders(values):
    v = np.asarray(values, dtype=float)
    return np.log2(v[:-1] / v[1:])


F10 = 10e9


# ---------------------------------------------------------------- (f) hashes, (e) refusals: not slow

HASHES = {3: "b9f842ce29815049be614d9ea6626dffa4c3cc908c5562004d03fd6ae8bfe477",
          6: "14d0a2e14441bc8da21400fef5c30d2712ba94e1a66cdab8e96b0b8857f63cfd",
          12: "2d81de35ddae73afc15ef1407919d7ce952b46d61faad59a9b6c837a872b4f3f"}


@pytest.mark.parametrize("m", [3, 6])
def test_f_canonical_hash(m):
    h = canonical_sha256(guide(m))
    print(f"m={m}: {h}")
    assert h == HASHES[m]


@pytest.mark.slow
def test_f_canonical_hash_finest():
    h = canonical_sha256(guide(12))
    print(f"m=12: {h}")
    assert h == HASHES[12]


@pytest.mark.parametrize("eps", [None, 2.0, 2.0 + 0.1j])
@pytest.mark.parametrize("m", [3, 6])
def test_reciprocity(m, eps):
    r = run(m, F10, eps, "port")["reciprocity"]
    print(f"m={m} eps={eps}: |S12 - S21|/|S21| = {r:.2e}")
    assert r <= 1e-10


def _call(mesh=None, **kw):
    args = dict(frequency=F10, relative_permittivity=1.0, port_faces=["z0", "z1"], driven_port="z0")
    args.update(kw)
    return solve_time_harmonic_electric_field_3d(mesh if mesh is not None else guide(3), **args)


@pytest.mark.parametrize("f", [7.0e9, 15.5e9])
def test_e_refuses_outside_single_mode_band(f):
    with pytest.raises(ValueError, match="single-mode"):
        _call(frequency=f)


def test_e_refuses_no_port():
    with pytest.raises(ValueError, match="at least one port"):
        scattering_matrix_3d(guide(3), frequency=F10, relative_permittivity=1.0, port_faces=[])


def test_e_refuses_port_geometry():
    base = guide(3)
    faces = base.tagged_faces
    # every exterior face keeps exactly one tag (the mesh contract)
    others = {k: v for k, v in faces.items() if k not in ("z0", "x0")}
    bent = Mesh3D(base.nodes, base.tets, tagged_faces={**others, "bent": np.vstack([faces["z0"], faces["x0"]])})
    with pytest.raises(ValueError, match="planar"):
        _call(bent, port_faces=["bent", "z1"])
    p = base.nodes[faces["z0"]].mean(axis=1)
    inside = p[:, 0] / A + p[:, 1] / B < 1.0
    rest = {k: v for k, v in faces.items() if k != "z0"}
    tri = Mesh3D(base.nodes, base.tets, tagged_faces={**rest, "tri": faces["z0"][inside],
                                                      "z0_rest": faces["z0"][~inside]})
    with pytest.raises(ValueError, match="rectangle"):
        _call(tri, port_faces=["tri", "z1"])
    square = box_mesh(0.02, 0.02, 0.04, 3, 3, 6)
    with pytest.raises(ValueError, match="square"):
        _call(square)


def test_e_refuses_material_next_to_port_and_active_material():
    base = guide(3)
    zc = base.nodes[base.tets][:, :, 2].mean(axis=1)
    near = Mesh3D(base.nodes, base.tets, regions=(zc < 0.01).astype(int), region_names=["vacuum", "fill"],
                  tagged_faces=base.tagged_faces)
    with pytest.raises(ValueError, match="must be vacuum"):
        _call(near, relative_permittivity={"vacuum": 1.0, "fill": 2.0})
    with pytest.raises(ValueError, match="must be vacuum"):
        _call(near, relative_permittivity={"vacuum": 1.0, "fill": 2.0}, port_faces=["z1"], driven_port="z1",
              absorbing_faces=["z0"])
    with pytest.raises(ValueError, match="passive"):
        _call(guide(3, slab=True), relative_permittivity={"vacuum": 1.0, "slab": 2.0 - 0.1j})


def test_e_refuses_two_conditions_and_text():
    with pytest.raises(ValueError, match="more than one boundary condition"):
        _call(absorbing_faces=["z1"])
    with pytest.raises(TypeError):
        _call(frequency="1e10")
    with pytest.raises(TypeError):
        _call(relative_permittivity="2")
    with pytest.raises(TypeError):
        _call(port_faces="z0")
    with pytest.raises(ValueError, match="driven_port"):
        _call(driven_port="x0")


def test_e_refuses_a_singular_system():
    """A closed PEC cube beside the guide, driven at its own discrete resonance: singular, refused by name."""
    import scipy.sparse.linalg as sla
    from galerkin.edge3d import assemble_curlcurl_3d, assemble_edge_mass_3d

    g = guide(3)
    cube = box_mesh(0.02, 0.02, 0.02, 3, 3, 3)
    space = EdgeSpace3D(cube)
    free = np.setdiff1d(np.arange(space.num_edges), space.boundary_edge_ids())
    k = assemble_curlcurl_3d(space)[free][:, free].tocsc()
    mm = assemble_edge_mass_3d(space)[free][:, free].tocsc()
    lam = sla.eigsh(k, k=1, M=mm, sigma=(2 * np.pi * 10.6e9 / C0) ** 2, which="LM")[0][0]
    f = np.sqrt(lam) * C0 / (2 * np.pi)
    assert 7.5e9 < f < 14.9e9
    shift = np.array([0.1, 0.0, 0.0])
    nodes = np.vstack([g.nodes, cube.nodes + shift])
    tets = np.vstack([g.tets, cube.tets + g.num_nodes])
    cube_faces = np.vstack([v for v in cube.tagged_faces.values()]) + g.num_nodes
    both = Mesh3D(nodes, tets, tagged_faces={**g.tagged_faces, "cube": cube_faces})
    with pytest.raises(ValueError, match="singular Maxwell system"):
        _call(both, frequency=f)


# ---------------------------------------------------------------- (a)-(d): orders need m = 12 (slow)

@pytest.mark.slow
def test_a_empty_guide():
    rows = [run(m, F10, None, "port") for m in LEVELS]
    e = [r["e_rel"] for r in rows]
    c = [r["curl_rel"] for r in rows]
    s21 = [abs(r["s21"] - r["s21_exact"]) / abs(r["s21_exact"]) for r in rows]
    s11 = [abs(r["s11"]) for r in rows]
    for name, v in (("E L2", e), ("curl", c), ("S21 rel", s21), ("|S11|", s11)):
        print(f"(a) {name}: {['%.3e' % x for x in v]} orders {np.round(orders(v), 3)}")
    print("(a) reciprocity", [f"{r['reciprocity']:.1e}" for r in rows],
          "|1-|S11|^2-|S21|^2|", [f"{abs(1 - abs(r['s11'])**2 - abs(r['s21'])**2):.2e}" for r in rows])
    assert abs(orders(e)[-1] - 1.0) <= 0.2
    assert abs(orders(c)[-1] - 1.0) <= 0.2
    assert abs(orders(s21)[-1] - 2.0) <= 0.3
    assert orders(s11)[-1] >= 1.7
    assert all(r["reciprocity"] <= 1e-10 for r in rows)


@pytest.mark.slow
@pytest.mark.parametrize("eps", [2.0, 2.0 + 0.1j])
def test_b_dielectric_section(eps):
    rows = [run(m, F10, eps, "port") for m in LEVELS]
    s11 = [abs(r["s11"] - r["s11_exact"]) / abs(r["s11_exact"]) for r in rows]
    s21 = [abs(r["s21"] - r["s21_exact"]) / abs(r["s21_exact"]) for r in rows]
    e = [r["e_rel"] for r in rows]
    c = [r["curl_rel"] for r in rows]
    for name, v in (("S11 rel", s11), ("S21 rel", s21), ("E L2", e), ("curl", c)):
        print(f"(b) eps={eps} {name}: {['%.3e' % x for x in v]} orders {np.round(orders(v), 3)}")
    balance = [1 - abs(r["s11"]) ** 2 - abs(r["s21"]) ** 2 for r in rows]
    if np.imag(eps) == 0:
        print(f"(b) |1 - sum|S|^2|: {['%.2e' % abs(x) for x in balance]}")
    else:
        diff = [abs(bal - r["absorbed"]) / r["absorbed"] for bal, r in zip(balance, rows)]
        print(f"(b) 1-sum|S|^2 {['%.5f' % x for x in balance]} absorbed {['%.5f' % r['absorbed'] for r in rows]} "
              f"rel diff {['%.2e' % x for x in diff]} orders {np.round(orders(diff), 3)}")
    print("(b) reciprocity", [f"{r['reciprocity']:.1e}" for r in rows])
    assert abs(orders(s11)[-1] - 2.0) <= 0.3
    assert abs(orders(s21)[-1] - 2.0) <= 0.3
    assert abs(orders(e)[-1] - 1.0) <= 0.2
    assert all(r["reciprocity"] <= 1e-10 for r in rows)


def resonance_frequency():
    """Closed-form minimum of |S11| near 8.03 GHz for the shorted guide with the lossy slab (golden section)."""
    def obj(f):
        return abs(closed_form(f, 2.0 + 0.1j, "pec")[0])
    lo, hi = 7.8e9, 8.3e9
    r = (np.sqrt(5) - 1) / 2
    for _ in range(200):
        x1, x2 = hi - r * (hi - lo), lo + r * (hi - lo)
        if obj(x1) < obj(x2):
            hi = x2
        else:
            lo = x1
    return 0.5 * (lo + hi)


@pytest.mark.slow
@pytest.mark.parametrize("scale", [0.98, 1.0, 1.02])
def test_c_shorted_guide_near_resonance(scale):
    f_r = resonance_frequency()
    f = f_r * scale
    rows = [run(m, f, 2.0 + 0.1j, "pec") for m in LEVELS]
    absolute = [abs(r["s11"] - r["s11_exact"]) for r in rows]
    relative = [a / abs(r["s11_exact"]) for a, r in zip(absolute, rows)]
    print(f"(c) f_r = {f_r / 1e9:.6f} GHz, |S11(f_r)| exact {abs(closed_form(f_r, 2.0 + 0.1j, 'pec')[0]):.5f}")
    print(f"(c) f = {f / 1e9:.5f} GHz: abs {['%.3e' % x for x in absolute]} orders {np.round(orders(absolute), 3)}; "
          f"rel {['%.3e' % x for x in relative]}; |S11_h| {['%.5f' % abs(r['s11']) for r in rows]}")
    assert abs(orders(absolute)[-1] - 2.0) <= 0.3


@pytest.mark.slow
@pytest.mark.parametrize("f", [9e9, 10e9, 12e9])
def test_d_absorbing_end(f):
    k0 = k0_of(f)
    beta = _beta(k0, 1.0).real
    r_abc = (beta - k0) / (beta + k0)
    rows = [run(m, f, None, "abc") for m in LEVELS]
    exact = r_abc * np.exp(2j * beta * L)
    assert abs(rows[0]["s11_exact"] - exact) <= 1e-12 * abs(exact)      # closed form = R e^{2 i beta L}
    rel = [abs(r["s11"] - exact) / abs(exact) for r in rows]
    print(f"(d) f = {f / 1e9:g} GHz, R = {r_abc:.5f}: rel {['%.3e' % x for x in rel]} orders {np.round(orders(rel), 3)}")
    assert abs(orders(rel)[-1] - 2.0) <= 0.3
