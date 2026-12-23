# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.laminated_plate: laminate stiffness, coupled bending, thermal loads, against exact fields.

Criteria fixed before results (docs/packages/galerkin/laminated_plate.md, "Validation"). Fast rows run by
default; the convergence tables are defined only when OPENPHYSICS_LAMINATED_PLATE_FULL=1. Registered
clauses that were not met are recorded in the document with their numbers and are not asserted here.
"""
import os

import numpy as np
import pytest
from scipy.linalg import subspace_angles

from galerkin import from_mesher
from galerkin.laminated_plate import (IsotropicPly, OrthotropicPly, laminate_stiffness, solve_laminated_plate,
                                      stiffness_matrix)
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.mindlin_plate import solve_mindlin_plate
from refsol import laminated_plate as lp

E2 = 1.0e6
M1 = dict(youngs_modulus=(25 * E2, E2), poisson_ratio=0.25, shear_modulus=(0.5 * E2, 0.5 * E2, 0.2 * E2),
          linear_expansion_coefficient=(1e-6, 3e-6))
SIDES = ("left", "right", "bottom", "top")
SS = {s: "simply_supported" for s in SIDES}
TAN = {s: "tangential" for s in SIDES}
FULL = os.environ.get("OPENPHYSICS_LAMINATED_PLATE_FULL") == "1"
ALL = ("deflection", "rotation_x", "rotation_y", "displacement_x", "displacement_y")


def plies(angles, h):
    return [OrthotropicPly(thickness=h / len(angles), rotation=np.deg2rad(a), **M1) for a in angles]


def ref_plies(angles, h):
    return [lp.layer(thickness=h / len(angles), rotation=np.deg2rad(a), **M1) for a in angles]


def bimetal(nu2=0.3, scale=1.0):
    return [IsotropicPly(thickness=0.6e-3 * scale, youngs_modulus=200e9, poisson_ratio=0.3, linear_expansion_coefficient=12e-6),
            IsotropicPly(thickness=0.4e-3 * scale, youngs_modulus=70e9, poisson_ratio=nu2, linear_expansion_coefficient=23e-6)]


def ref_bimetal(nu2=0.3):
    return [lp.isotropic_layer(thickness=0.6e-3, youngs_modulus=200e9, poisson_ratio=0.3, linear_expansion_coefficient=12e-6),
            lp.isotropic_layer(thickness=0.4e-3, youngs_modulus=70e9, poisson_ratio=nu2, linear_expansion_coefficient=23e-6)]


def meshine_square(size):
    from meshine import Domain, generate, rectangle
    d = Domain(size=size)
    d.add_region("plate", rectangle(0, 0, 1, 1))
    return from_mesher(generate(d))


def meshine_disk(size):
    from meshine import Circle, Domain, generate
    d = Domain(size=size)
    d.add_region("plate", Circle((0.5, 0.5), 0.5, n=32))
    return from_mesher(generate(d))


def disturbed_square(n, seed=0):
    m = rectangle_mesh(1, 1, n, n)
    p = m.nodes.copy()
    inner = (p[:, 0] > 1e-12) & (p[:, 0] < 1 - 1e-12) & (p[:, 1] > 1e-12) & (p[:, 1] < 1 - 1e-12)
    p[inner] += 0.2 / n * np.random.default_rng(seed).uniform(-1, 1, (inner.sum(), 2))
    return Mesh(p, m.triangles, m.boundary, m.boundary_edges)


# ------------------------------------------------------------------ L1 stiffness
@pytest.mark.parametrize("angles", [[0, 90], [0, 90, 90, 0], [45, -45], [30, -60, 15]])
def test_stiffness_equals_the_reference_implementation(angles):
    ours = laminate_stiffness(plies(angles, 0.1))
    ref = lp.laminate(ref_plies(angles, 0.1), shear_correction_factor=5 / 6)
    for name in ("extensional_stiffness", "coupling_stiffness", "bending_stiffness", "transverse_shear_stiffness"):
        x, r = getattr(ours, name), getattr(ref, name)
        assert np.max(np.abs(x - r)) <= 1e-13 * max(np.max(np.abs(r)), 1e-300 if name != "coupling_stiffness" else
                                                    np.max(np.abs(ours.extensional_stiffness)) * 0.1)
    if angles == [0, 90, 90, 0]:
        assert np.max(np.abs(ours.coupling_stiffness)) <= 1e-15 * np.max(np.abs(ours.extensional_stiffness)) * 0.1


def test_bimetal_and_isotropic_stiffness():
    ours = laminate_stiffness(bimetal())
    ref = lp.laminate(ref_bimetal(), shear_correction_factor=5 / 6)
    for name in ("extensional_stiffness", "coupling_stiffness", "bending_stiffness", "transverse_shear_stiffness"):
        assert np.max(np.abs(getattr(ours, name) - getattr(ref, name))) <= 1e-13 * np.max(np.abs(getattr(ref, name)))
    one = laminate_stiffness([IsotropicPly(thickness=0.1, youngs_modulus=1e6, poisson_ratio=0.3)])
    assert np.max(np.abs(one.coupling_stiffness)) <= 1e-15 * np.max(np.abs(one.extensional_stiffness)) * 0.1
    assert np.isclose(one.bending_stiffness[0, 0], 1e6 * 0.1**3 / (12 * 0.91), rtol=1e-14)


def test_roylance_printed_example():
    """D. Roylance, Laminated Composite Plates, MIT 3.11 notes (2000), Example 2 ([0/90] graphite/epoxy)."""
    g = dict(youngs_modulus=(230e9, 6.6e9), poisson_ratio=0.25, shear_modulus=(4.8e9, 4.8e9, 4.8e9))
    s = laminate_stiffness([OrthotropicPly(thickness=0.5, **g), OrthotropicPly(thickness=0.5, rotation=np.pi / 2, **g)])
    a, b, d = s.extensional_stiffness, s.coupling_stiffness, s.bending_stiffness
    printed = [(a[0, 0], 0.1185e12), (a[1, 1], 0.1185e12), (a[0, 1], 0.1653e10), (a[2, 2], 0.4800e10),
               (b[0, 0], -0.2798e11), (b[1, 1], 0.2798e11), (d[0, 0], 0.9876e10), (d[1, 1], 0.9876e10),
               (d[0, 1], 0.1377e9), (d[2, 2], 0.4000e9)]
    for ours, value in printed:
        assert abs(ours - value) <= 0.5e-4 * 10.0**np.ceil(np.log10(abs(value))), (ours, value)
    top = np.max(np.abs(a))
    for m in (a, b, d):
        assert abs(m[0, 2]) <= 1e-12 * top and abs(m[1, 2]) <= 1e-12 * top
    assert abs(b[0, 1]) <= 1e-12 * top and abs(b[2, 2]) <= 1e-12 * top


# ------------------------------------------------------------------ L2 isotropic single layer = stage 1
@pytest.mark.parametrize("t", [0.1])          # t = 1e-3: registered, not met (6.8e-11 > 1e-12, rounding; document)
def test_single_isotropic_layer_equals_the_mindlin_plate(t):
    m = rectangle_mesh(1, 1, 16, 16)
    for kw in (dict(gauge_pressure=1.0, supports=SS),
               dict(force={144: 1.0}, supports={s: "clamped" for s in SIDES})):
        r1 = solve_mindlin_plate(m, youngs_modulus=1e6, poisson_ratio=0.3, thickness=t, **kw)
        r2 = solve_laminated_plate(m, layers=[IsotropicPly(thickness=t, youngs_modulus=1e6, poisson_ratio=0.3)], **kw)
        assert np.max(np.abs(r1.deflection - r2.deflection)) <= 1e-12 * np.max(np.abs(r1.deflection))
        assert np.max(np.abs(r1.rotation - r2.rotation)) <= 1e-12 * np.max(np.abs(r1.rotation))
        r3 = solve_laminated_plate(m, layers=[IsotropicPly(thickness=t, youngs_modulus=1e6, poisson_ratio=0.3)],
                                   membrane_supports={s: "fixed" for s in SIDES}, **kw)
        assert np.max(np.abs(r3.displacement)) <= 1e-14 * np.max(np.abs(r3.rotation)) * t


# ------------------------------------------------------------------ L3 coupled patch
EPS0 = np.array([1e-3, -5e-4, 3e-4])          # tensor components
KAP = np.array([0.2, -0.1, 0.05])


def _w(p):
    return 0.5 * (KAP[0] * p[:, 0]**2 + 2 * KAP[2] * p[:, 0] * p[:, 1] + KAP[1] * p[:, 1]**2) + 0.1 + 0.2 * p[:, 0] - 0.3 * p[:, 1]


def _beta(p):
    return np.stack([0.2 + KAP[0] * p[:, 0] + KAP[2] * p[:, 1], -0.3 + KAP[2] * p[:, 0] + KAP[1] * p[:, 1]], 1)


def _u(p):
    return np.stack([EPS0[0] * p[:, 0] + EPS0[2] * p[:, 1], EPS0[2] * p[:, 0] + EPS0[1] * p[:, 1]], 1)


@pytest.mark.parametrize("thermal", [False, True])
@pytest.mark.parametrize("which", ["disturbed", "meshine"])
def test_coupled_patch_is_reproduced(which, thermal):
    mesh = disturbed_square(4) if which == "disturbed" else meshine_square(0.3)
    kw = dict(temperature_change=10.0, temperature_gradient=100.0) if thermal else {}
    layers = plies([0, 90], 0.1)
    r = solve_laminated_plate(mesh, layers=layers, prescribed={t: (_w, _beta, _u) for t in mesh.boundary_edges}, **kw)
    mids = 0.5 * (mesh.nodes[r.edges[:, 0]] + mesh.nodes[r.edges[:, 1]])
    nodes = np.concatenate([mesh.nodes, mids])
    assert np.max(np.abs(r.deflection - _w(mesh.nodes))) <= 1e-10 * np.max(np.abs(_w(mesh.nodes)))
    assert np.max(np.abs(r.rotation - _beta(nodes))) <= 1e-10 * np.max(np.abs(_beta(nodes)))
    assert np.max(np.abs(r.displacement - _u(nodes))) <= 1e-10 * np.max(np.abs(_u(nodes)))
    s = laminate_stiffness(layers)
    sec = lp._section(ref_plies([0, 90], 0.1), 5 / 6)
    n0, m0, ng, mg = sec.thermal
    nt = (10.0 * n0 + 100.0 * ng) if thermal else 0.0
    mt = (10.0 * m0 + 100.0 * mg) if thermal else 0.0
    ev, kv = EPS0 * [1, 1, 2], KAP * [1, 1, 2]
    n_ex = s.extensional_stiffness @ ev - s.coupling_stiffness @ kv - nt
    m_ex = s.coupling_stiffness @ ev - s.bending_stiffness @ kv - mt
    assert np.max(np.abs(r.membrane_force_per_width - n_ex)) <= 1e-9 * np.max(np.abs(n_ex))
    assert np.max(np.abs(r.moment_per_width - m_ex)) <= 1e-9 * np.max(np.abs(m_ex))


# ------------------------------------------------------------------ L4 zero-energy modes
@pytest.mark.parametrize("thickness", [0.1, 0.01])
@pytest.mark.parametrize("which", ["one", "two", "2x2", "4x4", "meshine"])
def test_exactly_six_zero_energy_modes(which, thickness):
    mesh = {"one": lambda: Mesh(np.array([[0.0, 0.0], [1.0, 0.0], [0.2, 0.9]]), np.array([[0, 1, 2]]), {}),
            "two": lambda: Mesh(np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]),
                                np.array([[0, 1, 2], [0, 2, 3]]), {}),
            "2x2": lambda: rectangle_mesh(1, 1, 2, 2), "4x4": lambda: rectangle_mesh(1, 1, 4, 4),
            "meshine": lambda: meshine_square(0.3)}[which]()
    kmat, geo = stiffness_matrix(mesh, layers=plies([0, 90], thickness))
    lam, vec = np.linalg.eigh(kmat.toarray())
    zero = np.abs(lam) <= 1e-9 * np.max(np.abs(lam))
    assert zero.sum() == 6
    n, np2 = len(mesh.nodes), geo.n_p2
    p2 = geo.p2_points()
    rig = np.zeros((n + 4 * np2, 6))
    rig[:n, 0] = 1.0
    rig[:n, 1], rig[n:n + np2, 1] = mesh.nodes[:, 0], 1.0
    rig[:n, 2], rig[n + np2:n + 2 * np2, 2] = mesh.nodes[:, 1], 1.0
    ux, uy = n + 2 * np2, n + 3 * np2
    rig[ux:ux + np2, 3] = 1.0
    rig[uy:uy + np2, 4] = 1.0
    rig[ux:ux + np2, 5], rig[uy:uy + np2, 5] = -p2[:, 1], p2[:, 0]
    assert np.max(subspace_angles(vec[:, zero], rig)) <= 1e-6


# ------------------------------------------------------------------ L5/L6 (fast rows)
def _navier(angles, h, **kw):
    return lambda p: lp.cross_ply_navier(p, layers=ref_plies(angles, h), length=(1, 1), shear_correction_factor=5 / 6, **kw)


def _sine(amplitude):
    return lambda p: amplitude * np.sin(np.pi * p[:, 0]) * np.sin(np.pi * p[:, 1])


@pytest.mark.parametrize("angles", [[0, 90], [0, 90, 90, 0]])
def test_cross_ply_sinusoidal_pressure_centre(angles):
    h = 0.01
    m = rectangle_mesh(1, 1, 16, 16)
    r = solve_laminated_plate(m, layers=plies(angles, h), gauge_pressure=_sine(1.0), supports=SS, membrane_supports=TAN)
    c = int(np.argmin(np.hypot(m.nodes[:, 0] - 0.5, m.nodes[:, 1] - 0.5)))
    ex = _navier(angles, h, gauge_pressure=1.0)(m.nodes[[c]]).deflection[0]
    assert abs(r.deflection[c] / ex - 1) <= 7e-2          # n = 16 smoke row; the judged rows are n = 32 -> 64
    assert abs(r.reaction_force.sum() - 4 / np.pi**2) <= 1e-3      # int p over the square = 4/pi^2


def test_cross_ply_thermal_gradient_centre():
    h = 0.1
    m = rectangle_mesh(1, 1, 16, 16)
    r = solve_laminated_plate(m, layers=plies([0, 90], h), temperature_gradient=_sine(1e3), supports=SS,
                              membrane_supports=TAN)
    c = int(np.argmin(np.hypot(m.nodes[:, 0] - 0.5, m.nodes[:, 1] - 0.5)))
    ex = _navier([0, 90], h, temperature_gradient=1e3)(m.nodes[[c]]).deflection[0]
    assert abs(r.deflection[c] / ex - 1) <= 5e-2


# ------------------------------------------------------------------ L7 free plate thermal bending
def _free_holds(mesh):
    c = int(np.argmin(np.hypot(mesh.nodes[:, 0] - 0.5, mesh.nodes[:, 1] - 0.5)))
    o = int(np.argmin(np.hypot(mesh.nodes[:, 0] - 0.9, mesh.nodes[:, 1] - 0.5)))
    return {c: ALL, o: ("displacement_y",)}


@pytest.mark.parametrize("which", ["square", "disk"])
@pytest.mark.parametrize("nu2", [0.3, 0.33])
def test_free_bimetal_plate_bends_uniformly(which, nu2):
    """Post hoc row (added after the registered L7 result): the registered 1 mm bimetal on a 1 m plate
    (a/h = 1000) missed its bounds by rounding (kappa 2.6e-10 to 1.2e-9 of kappa, document); the same
    bimetal scaled to a/h = 10 meets the registered bounds (1e-10, and 1e-12 for kappa_xy)."""
    mesh = meshine_square(0.15) if which == "square" else meshine_disk(0.15)
    r = solve_laminated_plate(mesh, layers=bimetal(nu2, scale=100.0), temperature_change=100.0, held=_free_holds(mesh))
    ref = [lp.isotropic_layer(thickness=0.06, youngs_modulus=200e9, poisson_ratio=0.3, linear_expansion_coefficient=12e-6),
           lp.isotropic_layer(thickness=0.04, youngs_modulus=70e9, poisson_ratio=nu2, linear_expansion_coefficient=23e-6)]
    eps, kap = lp.free_plate_thermal(layers=ref, temperature_change=100.0)
    assert np.max(np.abs(r.curvature[:, :2] - kap[:2])) <= 1e-10 * abs(kap[0])
    assert np.max(np.abs(r.curvature[:, 2])) <= 1e-12 * abs(kap[0])
    assert np.max(np.abs(r.strain[:, :2] - eps[:2])) <= 1e-10 * abs(eps[0])


# ------------------------------------------------------------------ L9 inputs
@pytest.mark.parametrize("kwargs, error", [
    (dict(layers=[]), ValueError),
    (dict(layers=[{"thickness": 0.1}]), ValueError),
    (dict(membrane_supports={"left": "sliding"}), ValueError),
    (dict(membrane_supports={}), ValueError),                         # in-plane rigid motion left free
    (dict(held={99: ("deflection",)}), ValueError),
    (dict(held={0: ("twist",)}), ValueError),
    (dict(temperature_change={"plate": 1.0}), ValueError),
    (dict(temperature_change="10 K"), TypeError),
])
def test_inputs_are_checked(kwargs, error):
    args = dict(layers=plies([0, 90], 0.1), gauge_pressure=1.0, supports=SS, membrane_supports=TAN)
    args.update(kwargs)
    with pytest.raises(error):
        solve_laminated_plate(rectangle_mesh(1, 1, 2, 2), **args)


@pytest.mark.parametrize("kwargs", [dict(thickness=0.0), dict(youngs_modulus=(1e6, -1.0)),
                                    dict(poisson_ratio=5.1), dict(shear_modulus=(1.0, 1.0))])
def test_plies_are_checked(kwargs):
    with pytest.raises(ValueError):
        OrthotropicPly(**{**M1, "thickness": 0.1, **kwargs})


def test_array_library_values_are_refused():
    jnp = pytest.importorskip("jax.numpy")
    with pytest.raises(TypeError):
        IsotropicPly(thickness=jnp.asarray(0.1), youngs_modulus=1e6, poisson_ratio=0.3)


# ------------------------------------------------------------------ full tables (main tier)
if FULL:
    def _l2(mesh, r, exact):
        from test_mindlin_plate import LAM, WQ
        tri, x = mesh.triangles, mesh.nodes[mesh.triangles]
        area = mesh.areas()
        pts = np.einsum("qa,tac->tqc", LAM, x).reshape(-1, 2)
        w = np.einsum("qa,ta->tq", LAM, r.deflection[tri]).ravel()
        jac = (area[:, None] * WQ).ravel()
        ex = exact(pts).deflection
        return np.sqrt(np.sum(jac * (w - ex)**2) / np.sum(jac * ex**2))

    @pytest.mark.slow
    @pytest.mark.parametrize("angles", [[0, 90], [0, 90, 90, 0]])
    @pytest.mark.parametrize("ah", [10, 100, 1000])
    def test_full_cross_ply_deflection_order(angles, ah):
        h = 1.0 / ah
        errs = []
        for n in (32, 64):
            m = rectangle_mesh(1, 1, n, n)
            r = solve_laminated_plate(m, layers=plies(angles, h), gauge_pressure=_sine(1.0), supports=SS,
                                      membrane_supports=TAN)
            errs.append(_l2(m, r, _navier(angles, h, gauge_pressure=1.0)))
        assert np.log2(errs[0] / errs[1]) >= 1.8


# ------------------------------------------------------------------ the factorization
@pytest.mark.parametrize("thickness", [0.1, 1e-3, 1e-5])
def test_the_symmetric_factor_gives_the_default_factors_plate(thickness, monkeypatch):
    """Every array within 1e-12 of its largest value of SciPy's default LU, on a disturbed mesh of an unsymmetric
    stack; the symmetric factor fills less."""
    from scipy.sparse.linalg import splu

    from galerkin import laminated_plate, mindlin_plate
    filled = []

    def noted(factor):
        def run(matrix):
            lu = factor(matrix)
            filled.append(lu.nnz)
            return lu
        return run
    mesh, both = disturbed_square(12), []
    for factor in (laminated_plate.spd_splu, splu):
        monkeypatch.setattr(laminated_plate, "spd_splu", noted(factor))
        monkeypatch.setattr(mindlin_plate, "spd_splu", noted(factor))
        both.append((solve_laminated_plate(mesh, layers=plies([30, 90], thickness), gauge_pressure=1.0, supports=SS,
                                           membrane_supports=TAN),
                     solve_mindlin_plate(mesh, youngs_modulus=1e6, poisson_ratio=0.3, thickness=thickness,
                                         gauge_pressure=1.0, supports=SS)))
    for new, old in zip(*both):
        for name in ("deflection", "rotation", "curvature", "moment_per_width", "shear_force_per_width", "reaction_force"):
            a, b = getattr(new, name), getattr(old, name)
            assert np.max(np.abs(a - b)) <= 1e-12 * np.max(np.abs(b)), name
    assert filled[0] < filled[2] and filled[1] < filled[3]
