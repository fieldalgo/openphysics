# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.phase_field_ductile2d: the brittle and plastic limits, the homogeneous bar, energy, injections, refusals.

Criteria registered before the engine existed (2026-12-23, with amendment 1; thresholds as registered):
D1 the brittle limit (yield_stress None and 1e6 E give the brittle engine's arrays, SHA-256 equal, on the G1 bar and
the G2b opening bar); D2a the cross-check against galerkin.plasticity3d on a one-layer prism (1e-6); D2b the test's own
material-point integration of the same law along a uniaxial plane-strain path (first yield 1e-10, sigma_xx, sigma_zz
and p 1e-8); D3 the homogeneous bar with both mechanisms against the test's own uniform-state solution (1e-8); D7
energy and irreversibility; D8 the six injections. D4 to D6 run by hand with studies/phase_field_ductile2d_gates.py;
docs/packages/galerkin/phase_field_ductile2d.md records every measured value.
"""
import hashlib
import warnings

import numpy as np
import pytest

import galerkin.phase_field_ductile2d as ductile_module
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.mesh3d import Mesh3D
from galerkin.phase_field_ductile2d import (LARGE_PLASTIC_STRAIN, PhaseFieldConvergenceError,
                                            PhaseFieldDuctile2DResult, PhaseFieldLargePlasticStrainWarning,
                                            solve_phase_field_ductile_2d)
from galerkin.phase_field_fracture2d import solve_phase_field_fracture_2d
from galerkin.plasticity3d import solve_j2_plasticity_3d
from phase_field_meshes import E, GC, NU, nodes_on, tensor_mesh

ELL = 1e-3
H_RATIO = 100
TIGHT = dict(damage_tolerance=1e-12, energy_tolerance=1e-14)
pytestmark = [pytest.mark.filterwarnings("error::galerkin.phase_field_fracture2d.PhaseFieldResolutionWarning"),
              pytest.mark.filterwarnings("ignore:length_scale .* times the body's smaller extent:UserWarning")]
LAM, MU = E * NU / ((1 + NU) * (1 - 2 * NU)), E / (2 * (1 + NU))
BULK = LAM + 2 * MU / 3


# ------------------------------------------------------------------------------------------------ the reference
class MaterialPoint:
    """The test's own integration of the law at one point in plane strain, uniaxial stress (eps_zz = 0, sigma_yy = 0):
    the 3D backward Euler radial return of J2 with linear isotropic hardening, with eps_yy found by a scalar Newton
    iteration per increment. Undamaged (k = 0 makes the plastic path independent of d: a(d) = b(d))."""

    def __init__(self, yield_stress, hardening, nu=NU):
        self.sy, self.h = yield_stress, hardening
        lam, self.mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
        self.k = lam + 2 * self.mu / 3
        self.ep, self.p, self.eyy = np.zeros((3, 3)), 0.0, 0.0

    def _update(self, exx, eyy):
        eps = np.diag([exx, eyy, 0.0])
        dev = eps - np.trace(eps) / 3 * np.eye(3)
        s = 2 * self.mu * (dev - self.ep)
        q = np.sqrt(1.5 * np.sum(s * s))
        ep, p = self.ep, self.p
        f = q - (self.sy + self.h * p)
        if f > 0:
            dp = f / (3 * self.mu + self.h)
            ep = ep + 1.5 * dp * s / q
            p = p + dp
            s = 2 * self.mu * (dev - ep)
        return s + self.k * np.trace(eps) * np.eye(3), ep, p, dev - ep

    def step(self, exx):
        """sigma (3, 3), p and the elastic strain energy density at the new total strain exx."""
        eyy = self.eyy
        for _ in range(100):
            sig = self._update(exx, eyy)[0][1, 1]
            h = 1e-6 * max(abs(exx), 1e-9)
            slope = (self._update(exx, eyy + h)[0][1, 1] - self._update(exx, eyy - h)[0][1, 1]) / (2 * h)
            change = -sig / slope
            eyy += change
            if abs(change) <= 1e-16 * max(abs(exx), 1e-30):
                break
        sig, self.ep, self.p, edev = self._update(exx, eyy)
        self.eyy = eyy
        tr = exx + eyy
        psi = self.k / 2 * tr ** 2 + self.mu * np.sum(edev * edev)
        return sig, self.p, psi


def first_yield_stress(yield_stress, nu=NU):
    return yield_stress / np.sqrt(1 - nu + nu ** 2)


def _engine(mesh, **kw):
    base = dict(youngs_modulus=E, poisson_ratio=NU, critical_energy_release_rate=GC, length_scale=ELL)
    base.update(kw)
    return solve_phase_field_ductile_2d(mesh, **base)


def _bar(length, ux, path, **kw):
    mesh = rectangle_mesh(length, length / 2, 4, 2)
    return mesh, _engine(mesh, prescribed_displacement={("left", 0): 0.0, ("bottom", 1): 0.0, ("right", 0): ux},
                         load_factors=path, **kw)


# ------------------------------------------------------------------------------------------------ D1
def _arrays(result):
    return {name: getattr(result, name) for name in vars(result) if isinstance(getattr(result, name), np.ndarray)}


def _digest(array):
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def _brittle_limit_holds(mesh, **kw):
    brittle = solve_phase_field_fracture_2d(mesh, plane="strain", **kw)
    reference = {name: _digest(a) for name, a in _arrays(brittle).items()}
    for sy in (None, 1e6 * E):
        r = solve_phase_field_ductile_2d(mesh, yield_stress=sy, **kw)
        mine = _arrays(r)
        assert {name: _digest(mine[name]) for name in reference} == reference, sy
        assert not r.accumulated_plastic_strain_history.any() and not r.plastic_strain.any()
        assert not r.plastic_energy_per_depth.any() and not r.plastic_dissipation_per_depth.any()


@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_d1_the_brittle_limit_on_the_g1_bar(model):
    length = ELL / 2
    ec = np.sqrt(GC / (3 * E * ELL)) if model == "AT2" else np.sqrt(3 * GC / (8 * E * ELL))
    path = (list(np.linspace(0, 4 * ec, 41)[1:]) + list(np.linspace(4 * ec, 0, 11)[1:])
            + list(np.linspace(0, 4.5 * ec, 21)[1:]))
    mesh = rectangle_mesh(length, length / 2, 4, 2)
    for split in ("none", "volumetric-deviatoric"):
        _brittle_limit_holds(mesh, youngs_modulus=E, poisson_ratio=0.0, critical_energy_release_rate=GC,
                             length_scale=ELL, model=model, split=split, residual_stiffness=0.0,
                             prescribed_displacement={("left", 0): 0.0, ("bottom", 1): 0.0, ("right", 0): length},
                             load_factors=path, **TIGHT)


@pytest.mark.slow
@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_d1_the_brittle_limit_on_the_g2b_opening_bar(model):
    cells = 4
    mesh = tensor_mesh(np.linspace(0, 8 * ELL, 8 * cells + 1), np.linspace(-10 * ELL, 10 * ELL, 20 * cells + 1))
    seed = nodes_on(mesh, 1, 0.0, scale=ELL)
    ec = np.sqrt(3 * GC / (8 * E * ELL))
    corner = int(np.argmin(np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1] + 10 * ELL)))
    _brittle_limit_holds(mesh, youngs_modulus=E, poisson_ratio=NU, critical_energy_release_rate=GC, length_scale=ELL,
                         model=model, staggered_scheme="alternate", damage_tolerance=1e-4,
                         prescribed_displacement={("bottom", 1): 0.0, (corner, 0): 0.0, ("top", 1): 20 * ec * 20 * ELL},
                         load_factors=list(np.linspace(0, 1, 201)[1:]), prescribed_damage={int(n): 1.0 for n in seed})


# ------------------------------------------------------------------------------------------------ D2b
SY = 250e6
HARD = E / H_RATIO


def _d2b_path():
    """Total strains: to 5 times first yield in 25 increments, then elastic unloading to zero stress in 10."""
    e_first = first_yield_stress(SY) * (1 - NU ** 2) / E
    up = list(np.linspace(0, 5 * e_first, 26)[1:])
    point = MaterialPoint(SY, HARD)
    out = [point.step(e) for e in up]
    peak = out[-1][0][0, 0]
    down = list(np.linspace(up[-1], up[-1] - peak * (1 - NU ** 2) / E, 11)[1:])
    out += [point.step(e) for e in down]
    return e_first, np.array(up + down), out


def _patch_run(strains, e_unit, **kw):
    mesh = rectangle_mesh(ELL, ELL, 1, 1)
    corner = int(np.argmin(np.hypot(*mesh.nodes.T)))
    r = _engine(mesh, critical_energy_release_rate=1e12, length_scale=4 * ELL, model="AT1", residual_stiffness=0.0,
                yield_stress=SY, isotropic_hardening_modulus=HARD,
                prescribed_displacement={("left", 0): 0.0, (corner, 1): 0.0, ("right", 0): e_unit * ELL},
                load_factors=list(strains / e_unit), **kw)
    sxx = np.array([h[mesh.boundary["right"], 0].sum() / ELL for h in r.reaction_force_per_depth_history])
    return r, sxx


def _d2b_errors():
    e_first, strains, ref = _d2b_path()
    r, sxx = _patch_run(strains, e_first)
    ref_sxx = np.array([s[0][0, 0] for s in ref])
    ref_szz = np.array([s[0][2, 2] for s in ref])
    ref_p = np.array([s[1] for s in ref])
    scale = np.abs(ref_sxx).max()
    return dict(sxx=float(np.abs(sxx - ref_sxx).max() / scale),
                p=float(np.abs(r.accumulated_plastic_strain_history - ref_p[:, None]).max() / ref_p.max()),
                szz_last=float(np.abs(r.out_of_plane_stress - ref_szz[-1]).max() / scale),
                szz=float(np.abs(r.out_of_plane_stress_history - ref_szz[:, None]).max() / scale),
                damage=float(np.abs(r.damage_history).max()))


def test_d2b_first_yield_of_a_plane_strain_bar_in_uniaxial_stress():
    e_first = first_yield_stress(SY) * (1 - NU ** 2) / E
    r, sxx = _patch_run(np.array([1 - 1e-10, 1 + 1e-10]) * e_first, e_first)
    assert not r.accumulated_plastic_strain_history[0].any()
    assert (r.accumulated_plastic_strain_history[1] > 0).all()
    # the bracket is the yield point to 1e-10; its lower end is elastic and exact to rounding
    assert abs(sxx[0] / ((1 - 1e-10) * first_yield_stress(SY)) - 1) <= 1e-13


def test_d2b_the_uniaxial_path_against_the_tests_own_material_point():
    errors = _d2b_errors()
    assert errors["damage"] == 0.0
    assert errors["sxx"] <= 1e-8 and errors["szz"] <= 1e-8 and errors["p"] <= 1e-8, errors


# ------------------------------------------------------------------------------------------------ D2a
def hole_mesh(radius, n_theta, n_r, grading=1.6):
    """A quarter of a plate 8 a x 8 a with a hole of radius a at its centre, mapped from the arc to the outer
    square; tags bottom (y = 0), left (x = 0) and top (y = 4 a)."""
    pts = []
    for t in np.linspace(0, 1, n_r + 1) ** grading:
        for q in np.linspace(0, np.pi / 2, n_theta + 1):
            inner = radius * np.array([np.cos(q), np.sin(q)])
            if q <= np.pi / 4 + 1e-12:
                outer = np.array([4 * radius, 4 * radius * np.tan(q)])
            else:
                outer = np.array([4 * radius * np.cos(q) / np.sin(q), 4 * radius])
            pts.append(inner + t * (outer - inner))
    pts = np.array(pts)

    def nid(i, j):
        return j * (n_theta + 1) + i

    tris = []
    for j in range(n_r):
        for i in range(n_theta):
            a, b, c, d = nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)
            tris += [[a, b, c], [a, c, d]] if i < n_theta // 2 else [[a, b, d], [b, c, d]]
    tris = np.array(tris)
    q = pts[tris]
    area = (q[:, 1, 0] - q[:, 0, 0]) * (q[:, 2, 1] - q[:, 0, 1]) - (q[:, 2, 0] - q[:, 0, 0]) * (q[:, 1, 1] - q[:, 0, 1])
    tris[area < 0] = tris[area < 0][:, [0, 2, 1]]
    sides = {"bottom": [nid(0, j) for j in range(n_r + 1)], "left": [nid(n_theta, j) for j in range(n_r + 1)],
             "top": [nid(i, n_r) for i in range(n_theta // 2, n_theta + 1)]}
    return Mesh(pts, tris, {k: np.array(v) for k, v in sides.items()},
                {k: np.array([[v[m], v[m + 1]] for m in range(len(v) - 1)]) for k, v in sides.items()})


def extrude(mesh, depth):
    """One layer of the plane mesh, each prism cut into three tetrahedra by the global node order (conforming)."""
    n = len(mesh.nodes)
    nodes = np.vstack([np.column_stack([mesh.nodes, np.zeros(n)]), np.column_stack([mesh.nodes, np.full(n, depth)])])
    tets = []
    for tri in mesh.triangles:
        i, j, k = sorted(int(v) for v in tri)
        tets += [[i, j, k, k + n], [i, j, j + n, k + n], [i, i + n, j + n, k + n]]
    return Mesh3D(nodes, np.array(tets))


def test_d2a_the_plate_with_a_hole_cross_checked_on_a_one_layer_prism():
    """A cross-check, not an independent reference (an engine of the same repository). The prism is 1e-4 a thick:
    its tetrahedra are not the plane P1 discretisation, and the gap falls as the thickness squared (elastic reaction
    1.8e-6 at 1e-2 a, 1.8e-8 at 1e-3 a, 6e-9 at 1e-4 a on this mesh)."""
    a = 1e-3
    mesh = hole_mesh(a, 16, 12)
    n = len(mesh.nodes)
    depth = 1e-4 * a
    h = np.linalg.norm(mesh.nodes[mesh.triangles][:, [1, 2, 0]] - mesh.nodes[mesh.triangles], axis=2).max()
    kw = dict(critical_energy_release_rate=1e12, length_scale=2.5 * h, model="AT1", residual_stiffness=0.0)
    unit = 1e-6
    elastic = _engine(mesh, yield_stress=None, prescribed_displacement={("bottom", 1): 0.0, ("left", 0): 0.0,
                                                                        ("top", 1): unit}, load_factors=[1.0], **kw)
    s, szz = elastic.stress, elastic.out_of_plane_stress
    mean = (s[:, 0, 0] + s[:, 1, 1] + szz) / 3
    q = np.sqrt(1.5 * ((s[:, 0, 0] - mean) ** 2 + (s[:, 1, 1] - mean) ** 2 + (szz - mean) ** 2 + 2 * s[:, 0, 1] ** 2))
    u_first = unit * SY / q.max()
    factors = list(np.linspace(0, 2, 11)[1:])
    r2 = _engine(mesh, yield_stress=SY, isotropic_hardening_modulus=HARD, load_factors=factors,
                 prescribed_displacement={("bottom", 1): 0.0, ("left", 0): 0.0, ("top", 1): u_first}, **kw)
    supports = {(v, 2): 0.0 for v in range(2 * n)}
    for tag, comp, value in (("bottom", 1, 0.0), ("left", 0, 0.0), ("top", 1, u_first)):
        for v in mesh.boundary[tag]:
            supports[(int(v), comp)] = supports[(int(v) + n, comp)] = value
    r3 = solve_j2_plasticity_3d(extrude(mesh, depth), youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                                isotropic_hardening_modulus=HARD, prescribed_displacement=supports,
                                load_factors=factors, relative_tolerance=1e-11)
    top = mesh.boundary["top"]
    f2 = np.array([f[top, 1].sum() for f in r2.reaction_force_per_depth_history])
    f3 = np.array([f[np.concatenate([top, top + n]), 1].sum() / depth for f in r3.reaction_force_history])
    assert len(f3) == len(f2)
    p2 = r2.accumulated_plastic_strain_history
    p3 = r3.equivalent_plastic_strain_history.reshape(len(factors), -1, 3)
    assert p2[-1].max() > 0 and (p2[-1] > 0).sum() >= 20
    assert np.abs(f3 - f2).max() <= 1e-6 * np.abs(f2).max()
    assert np.abs(p3 - p2[:, :, None]).max() <= 1e-6 * p2[-1].max()


# ------------------------------------------------------------------------------------------------ D3
def _brittle_strength(model):
    e_prime = E / (1 - NU ** 2)
    if model == "AT2":
        return 9 / 16 * np.sqrt(e_prime * GC / (3 * ELL))
    return np.sqrt(3 * e_prime * GC / (8 * ELL))


def _uniform_damage(model, driving):
    if model == "AT2":
        return 2 * driving / (2 * driving + GC / ELL)
    return max(0.0, 1 - 3 * GC / (16 * ELL * driving)) if driving > 0 else 0.0


def _d3_path(model, ratio):
    sy = ratio * _brittle_strength(model) * np.sqrt(1 - NU + NU ** 2)     # first yield at ratio * sigma_c
    e_first = first_yield_stress(sy) * (1 - NU ** 2) / E
    out = 12 if ratio < 0.7 else 6
    path = (list(np.linspace(0, out * e_first, 41)[1:]) + list(np.linspace(out * e_first, out / 2 * e_first, 6)[1:])
            + list(np.linspace(out / 2 * e_first, 2 * out * e_first, 21)[1:]))
    return sy, e_first, np.array(path)


def d3_errors(model, ratio):
    """The homogeneous bar (k = 0, plane strain, uniaxial stress) against the uniform state of the same energy: the
    plastic path of MaterialPoint (independent of d at k = 0) and d = max(d_prev, D(psi + sigma_y p + H p^2 / 2))."""
    sy, e_first, path = _d3_path(model, ratio)
    length = ELL / 2
    mesh, r = _bar(length, e_first * length, list(path / e_first), model=model, residual_stiffness=0.0,
                   yield_stress=sy, isotropic_hardening_modulus=HARD, **TIGHT)
    point, envelope = MaterialPoint(sy, HARD), 0.0
    right = mesh.boundary["right"]
    out = dict(stress=0.0, p=0.0, d=0.0, d_max=0.0, p_max=0.0)
    scale = _brittle_strength(model)
    for k, e in enumerate(path):
        sig, p, psi = point.step(e)
        envelope = max(envelope, _uniform_damage(model, psi + sy * p + 0.5 * HARD * p * p))
        sigma = (1 - envelope) ** 2 * sig[0, 0]
        measured = r.reaction_force_per_depth_history[k][right, 0].sum() / (length / 2)
        out["stress"] = max(out["stress"], abs(measured - sigma) / max(abs(sigma), 1e-6 * scale))
        out["p"] = max(out["p"], float(np.abs(r.accumulated_plastic_strain_history[k] - p).max()))
        out["d"] = max(out["d"], float(np.abs(r.damage_history[k] - envelope).max()))
        out["d_max"], out["p_max"] = envelope, p
    return out


@pytest.mark.parametrize("model", ["AT2", "AT1"])
@pytest.mark.parametrize("ratio", [0.5, 0.8])
def test_d3_the_homogeneous_bar_with_both_mechanisms(model, ratio):
    errors = d3_errors(model, ratio)
    assert errors["d_max"] > 0.3 and errors["p_max"] > 0, errors
    assert errors["stress"] <= 1e-8 and errors["p"] <= 1e-8 and errors["d"] <= 1e-8, errors


# ------------------------------------------------------------------------------------------------ D7
def _notched_run(**kw):
    """A small notched plate in plane strain with plasticity and a crack that starts from the notch."""
    mesh = tensor_mesh(np.linspace(0, 8 * ELL, 25), np.linspace(-4 * ELL, 4 * ELL, 25))
    seed = nodes_on(mesh, 1, 0.0, hi=2.5 * ELL, scale=ELL)
    corner = int(np.argmin(np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1] + 4 * ELL)))
    base = dict(model="AT1", yield_stress=0.35 * _brittle_strength("AT1"), isotropic_hardening_modulus=HARD,
                prescribed_displacement={("bottom", 1): 0.0, (corner, 0): 0.0, ("top", 1): 8 * ELL * 4e-3},
                load_factors=list(np.linspace(0, 1, 13)[1:]) + [0.9, 0.8, 1.05, 1.1],
                prescribed_damage={int(n): 1.0 for n in seed}, length_scale=1.2 * ELL)
    base.update(kw)
    return mesh, _engine(mesh, **base)


def d7_check(result):
    """d and p never decrease, the plastic dissipation of every step is non-negative and the energy decrease held
    (the engine raises when a half-step raises E by more than 1e-12)."""
    assert np.all(np.diff(result.damage_history, axis=0) >= 0)
    assert np.all(np.diff(result.accumulated_plastic_strain_history, axis=0) >= 0)
    assert np.all(result.accumulated_plastic_strain_history[0] >= 0)
    assert np.all(result.plastic_dissipation_per_depth >= 0)


def test_d7_energy_and_irreversibility_on_a_notched_plate():
    mesh, r = _notched_run()
    d7_check(r)
    assert r.damage.max() >= 0.95 and r.accumulated_plastic_strain.max() > 0
    assert (r.accumulated_plastic_strain_history[-1] > 0).sum() > 10


# ------------------------------------------------------------------------------------------------ D8
def _inject(monkeypatch, kind):
    m = ductile_module
    if kind == "no coupling":
        # b = 1 throughout: the plastic terms are not degraded and do not drive the damage (b' = 0)
        monkeypatch.setattr(m, "_plastic_degradation", lambda d_nodes: np.ones(len(d_nodes)))
        monkeypatch.setattr(m, "_damage_plastic_density", lambda sy, h, p: np.zeros_like(p))
    elif kind == "a(d) twice":
        original = m._yield_radius
        monkeypatch.setattr(m, "_yield_radius", lambda g, b, sy, h, p: original(g, b, sy, h, p) / g)
    elif kind == "p decreases":
        monkeypatch.setattr(m, "_flow_increment", lambda f, denominator, active: f / denominator)
    elif kind == "out-of-plane dropped":
        monkeypatch.setattr(m, "_out_of_plane_strain", lambda eps_p: np.zeros(len(eps_p)))
    elif kind == "no hardening in the driving":
        monkeypatch.setattr(m, "_damage_plastic_density", lambda sy, h, p: sy * p)
    elif kind == "flow not deviatoric":
        monkeypatch.setattr(m, "_trial_deviator", lambda strain: np.column_stack(
            [strain[:, 0], strain[:, 1], np.zeros(len(strain)), strain[:, 2] / 2]))


def _d3_target():
    errors = d3_errors("AT2", 0.5)
    assert errors["stress"] <= 1e-8 and errors["p"] <= 1e-8 and errors["d"] <= 1e-8, errors


def _d2_target():
    errors = _d2b_errors()
    assert errors["sxx"] <= 1e-8 and errors["szz"] <= 1e-8 and errors["p"] <= 1e-8, errors


def _d7_target():
    d7_check(_notched_run(load_factors=list(np.linspace(0, 0.6, 7)[1:]) + [0.3, 0.0])[1])


@pytest.mark.parametrize("kind,target", [
    ("no coupling", _d3_target), ("a(d) twice", _d3_target), ("p decreases", _d7_target),
    ("out-of-plane dropped", _d2_target), ("no hardening in the driving", _d3_target),
    ("flow not deviatoric", _d2_target)])
def test_d8_each_injection_is_caught(kind, target, monkeypatch):
    _inject(monkeypatch, kind)
    with pytest.raises((AssertionError, PhaseFieldConvergenceError)):
        target()


# ------------------------------------------------------------------------------------------------ inputs
def _small(**kw):
    base = dict(yield_stress=SY, prescribed_displacement={("left", 0): 0.0, ("bottom", 1): 0.0, ("right", 0): 1e-7},
                load_factors=[1.0])
    base.update(kw)
    return _engine(rectangle_mesh(ELL, ELL / 2, 4, 2), **base)


@pytest.mark.parametrize("kwargs,error,text", [
    (dict(plane="stress"), ValueError, "plane stress is not in this engine"),
    (dict(split="spectral"), ValueError, "'spectral' is not offered with plasticity"),
    (dict(split="volumetric"), ValueError, "split"),
    (dict(yield_stress=0.0), ValueError, "yield_stress"),
    (dict(yield_stress=-1.0), ValueError, "yield_stress"),
    (dict(yield_stress="250 MPa"), TypeError, "yield_stress"),
    (dict(isotropic_hardening_modulus=-1.0), ValueError, "isotropic_hardening_modulus"),
    (dict(isotropic_hardening_modulus=np.inf), ValueError, "isotropic_hardening_modulus"),
    (dict(model="AT3"), ValueError, "model"),
    (dict(residual_stiffness=0.5), ValueError, "residual_stiffness"),
])
def test_invalid_input_is_refused(kwargs, error, text):
    with pytest.raises(error, match=text):
        _small(**kwargs)


def test_the_result_units_and_a_large_plastic_strain_warns_once():
    r = _small()
    assert isinstance(r, PhaseFieldDuctile2DResult)
    for name in ("plastic_strain", "out_of_plane_stress", "out_of_plane_stress_history", "accumulated_plastic_strain",
                 "accumulated_plastic_strain_history", "plastic_energy_per_depth", "plastic_dissipation_per_depth"):
        assert name in r.UNITS
    assert r.plastic_strain.shape == (16, 3, 3)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        big = _small(critical_energy_release_rate=1e12, model="AT1",
                     prescribed_displacement={("left", 0): 0.0, ("bottom", 1): 0.0, ("right", 0): 0.15 * ELL},
                     load_factors=list(np.linspace(0, 1, 6)[1:]))
    found = [w for w in caught if issubclass(w.category, PhaseFieldLargePlasticStrainWarning)]
    assert len(found) == 1 and found[0].message.step_indices
    assert big.accumulated_plastic_strain.max() > LARGE_PLASTIC_STRAIN
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _small()
    assert not [w for w in caught if issubclass(w.category, PhaseFieldLargePlasticStrainWarning)]


def test_a_run_continued_from_its_plastic_state_follows_the_whole_run():
    e_first = first_yield_stress(SY) * (1 - NU ** 2) / E
    strains = np.array([1.5, 3.0, 2.0, 4.0]) * e_first
    whole, sxx = _patch_run(strains, e_first)
    first, _ = _patch_run(strains[:2], e_first)
    mesh = rectangle_mesh(ELL, ELL, 1, 1)
    corner = int(np.argmin(np.hypot(*mesh.nodes.T)))
    rest = _engine(mesh, critical_energy_release_rate=1e12, length_scale=4 * ELL, model="AT1", residual_stiffness=0.0,
                   yield_stress=SY, isotropic_hardening_modulus=HARD,
                   prescribed_displacement={("left", 0): 0.0, (corner, 1): 0.0, ("right", 0): e_first * ELL},
                   load_factors=[2.0, 4.0], initial_damage=first.damage, initial_plastic_strain=first.plastic_strain,
                   initial_equivalent_plastic_strain=first.accumulated_plastic_strain,
                   initial_displacement=first.displacement)
    assert np.abs(rest.accumulated_plastic_strain_history - whole.accumulated_plastic_strain_history[2:]).max() <= \
        1e-12 * whole.accumulated_plastic_strain.max()
    assert np.abs(rest.stress - whole.stress).max() <= 1e-10 * np.abs(whole.stress).max()
    bad = first.plastic_strain.copy()
    bad[:, 0, 0] += 1e-3
    with pytest.raises(ValueError, match="deviatoric"):
        _small(initial_plastic_strain=np.repeat(bad[:1], 16, axis=0), initial_equivalent_plastic_strain=np.zeros(16))
    with pytest.raises(ValueError, match="together"):
        _small(initial_plastic_strain=np.zeros((16, 3, 3)))
    with pytest.raises(ValueError, match="initial_equivalent_plastic_strain"):
        _small(initial_plastic_strain=np.zeros((16, 3, 3)), initial_equivalent_plastic_strain=-np.ones(16))


# ------------------------------------------------------------------------------------------------ the band checks
def _yielded_band_run(crack, top_uy, factors, cells=32, rows=2, yield_stress=400e6):
    """A 1 mm square plate, cells x cells (32), yield stress 400 MPa unless given, H 2 GPa, Gc 1e8 (no growth), AT2,
    l 0.1 mm, split "volumetric-deviatoric": the bottom held, the top moved top_uy times the factors with no sideways
    motion, the damage held at 1 on the middle node row and the one above it (rows=2), or on the middle row alone
    (rows=1), over the left half (edge) or the full width (through). The broken band yields (b(d) = 0 there): its
    whole deviator flows. Returns the closing and locking warnings."""
    from galerkin.phase_field_fracture2d import PhaseFieldBandLockingWarning, PhaseFieldCrackClosureWarning
    mesh = rectangle_mesh(1e-3, 1e-3, cells, cells)
    x, y = mesh.nodes.T
    h = 1e-3 / cells
    middle = cells // 2
    held = (np.abs(y - middle * h) < 1e-12) | ((np.abs(y - (middle + 1) * h) < 1e-12) & (rows == 2))
    held = held & (x <= 0.5e-3 + 1e-12) if crack == "edge" else held
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _engine(mesh, critical_energy_release_rate=1e8, length_scale=0.1e-3, model="AT2", split="volumetric-deviatoric",
                yield_stress=yield_stress, isotropic_hardening_modulus=2e9, load_factors=factors,
                prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 0): 0.0, ("top", 1): top_uy},
                prescribed_damage={int(i): 1.0 for i in np.flatnonzero(held)})
    closing = [w.message for w in caught if issubclass(w.category, PhaseFieldCrackClosureWarning)]
    locking = [w.message for w in caught if issubclass(w.category, PhaseFieldBandLockingWarning)]
    return closing, locking


@pytest.mark.parametrize("crack", ["edge", "through"])
def test_a_crack_pressed_shut_in_a_yielded_band_warns_closing(crack):
    """Pressed 1 um times 0.5, 1, 2, 4: the yielded band keeps almost no elastic contact strain (the flow takes the
    deviator), yet the net opening across it from the total strain, which the flow does not enter, is negative: every
    step warns PhaseFieldCrackClosureWarning, none calls the crack open (the comparison with split "none" is not
    made)."""
    closing, locking = _yielded_band_run(crack, -1e-6, [0.5, 1.0, 2.0, 4.0])
    assert len(closing) == 1 and closing[0].load_factors == [0.5, 1.0, 2.0, 4.0], closing
    assert not locking, locking
    assert "has yielded and is pressed shut" in str(closing[0]), closing


def test_a_crack_held_on_one_node_row_pressed_shut_in_a_yielded_band_warns_closing():
    """The crack held on one node row (no triangle has all three nodes broken), 48 x 48 cells, 250 MPa, pressed
    1 um times 1 and 2: both steps warn PhaseFieldCrackClosureWarning, neither calls the crack open (its contact
    share is below the limit 0.01). The closing text does not advise split "spectral"."""
    closing, locking = _yielded_band_run("edge", -1e-6, [1.0, 2.0], cells=48, rows=1, yield_stress=250e6)
    assert len(closing) == 1 and closing[0].load_factors == [1.0, 2.0], closing
    assert not locking, locking
    # on 32 x 32 cells at 400 MPa the first step has flowed over less than half the band: its contact share warns,
    # without the brittle engine's advice to use split "spectral", which this engine refuses
    closing, _ = _yielded_band_run("edge", -1e-6, [0.5], rows=1)
    text = str(closing[0])
    assert "drops contact energy" in text and "'spectral' is not offered" in text, text
    assert "use split='spectral'" not in text, text


@pytest.mark.parametrize("factors", [[0.5, 1.0, 0.8], [0.5, 1.0, 0.2, 0.0]])
def test_a_crack_pulled_open_and_unloaded_in_a_yielded_band_is_silent(factors):
    """Pulled 8 um times 0.5, 1 and unloaded to 0.8, or to 0.2 and 0: the comparison with split "none" starts from the
    accepted plastic state (without it, a false locking warning at 0.8 and at 0.2), and the net opening across the
    yielded band stays positive (0.84 to 1). The edge crack stays open: no warning."""
    closing, locking = _yielded_band_run("edge", 8e-6, factors)
    assert not closing and not locking, (closing, locking)


def test_the_band_checks_read_the_elastic_strain_of_the_plastic_state():
    """The strain the band checks read (elastic_strain) gives, through the brittle engine's plane-strain law, the
    in-plane stress of the 3D elastic state with a deviatoric eps_p (its out-of-plane part included): undamaged,
    k = 0, an arbitrary displacement and plastic strain."""
    from galerkin.phase_field_fracture2d import energy_density
    mesh = rectangle_mesh(ELL, ELL, 3, 3)
    body = ductile_module._DuctileBody(mesh, E, NU, "strain", "none", GC, ELL, "AT2", 0.0, yield_stress=None,
                                       hardening=0.0)
    rng = np.random.default_rng(1)
    eps = rng.normal(0, 1e-3, (len(mesh.triangles), 3, 3))
    eps = 0.5 * (eps + np.swapaxes(eps, 1, 2))
    eps[:, :2, 2] = eps[:, 2, :2] = 0.0
    eps -= np.trace(eps, axis1=1, axis2=2)[:, None, None] / 3 * np.eye(3)
    body.eps_p = np.column_stack([eps[:, 0, 0], eps[:, 1, 1], eps[:, 2, 2], eps[:, 0, 1]])
    u = rng.normal(0, 1e-3 * ELL, body.size)
    state = body.elastic(u, np.zeros(len(mesh.nodes)), tangent=False)
    stress = energy_density(body.elastic_strain(u, state), youngs_modulus=E, poisson_ratio=NU, plane="strain",
                            split="none", tangent=False)[2]
    assert np.abs(stress - state["stress"]).max() <= 1e-12 * np.abs(state["stress"]).max()
