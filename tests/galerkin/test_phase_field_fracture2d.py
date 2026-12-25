# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.phase_field_fracture2d: closed forms, profile, compression, stress/tangent and refusals.

Criteria registered before the solver existed (2026-12-22, with amendment 1; thresholds as registered):
G1 homogeneous bar against the closed forms of AT1 and AT2 with unloading and reloading (1e-8); G2 the optimal
damage profile and its surface energy on a strip (profile max error 2e-2 at c = l/16, L2 order >= 1.8 (AT2) and
>= 1.3 (AT1) over c = l/8 -> l/32, |Gc_eff/Gc - 1| <= 0.05 at c = l/8; the fitted mesh exponent over five meshes,
to c = l/64, is studies/phase_field_fracture2d_gates.py's); G5 compression with the splits; G8 the
resolution refusal and warning; G12 the splits' stress and tangent against central differences. The opening
crack (G2b), surfing, Griffith and shear cases are in test_phase_field_fracture2d_cracks.py;
docs/packages/galerkin/phase_field_fracture2d.md records every measured value.
"""

import warnings

import numpy as np
import pytest

from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.phase_field_fracture2d import (PhaseFieldBandLockingWarning, PhaseFieldConvergenceError, PhaseFieldFracture2DResult,
                                            PhaseFieldCrackClosureWarning, PhaseFieldLoadStepWarning,
                                             PhaseFieldResolutionWarning, _Body, energy_density,
                                             solve_phase_field_fracture_2d)
import phase_field_cases as cases
from phase_field_meshes import C_W, E, GC, NU, affine, graded, tensor_mesh

ELL = 1e-3
pytestmark = pytest.mark.filterwarnings("error::galerkin.phase_field_fracture2d.PhaseFieldResolutionWarning")
TIGHT = dict(damage_tolerance=1e-12, energy_tolerance=1e-14)


def _solve(mesh, **kw):
    base = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC,
                length_scale=ELL)
    base.update(kw)
    return solve_phase_field_fracture_2d(mesh, **base)


# ------------------------------------------------------------------------------------------------ G1
def _critical_strain(model):
    return np.sqrt(GC / (3 * E * ELL)) if model == "AT2" else np.sqrt(3 * GC / (8 * E * ELL))


def _homogeneous_damage(model, eps):
    if model == "AT2":
        return E * eps ** 2 * ELL / (E * eps ** 2 * ELL + GC)
    return max(0.0, 1 - 3 * GC / (8 * E * ELL * eps ** 2)) if eps > 0 else 0.0


@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_g1_homogeneous_bar_follows_the_closed_form_with_unloading(model):
    length = ELL / 2
    mesh = rectangle_mesh(length, length / 2, 4, 2)
    ec = _critical_strain(model)
    path = (list(np.linspace(0, 4 * ec, 41)[1:]) + list(np.linspace(4 * ec, 0, 11)[1:])
            + list(np.linspace(0, 4.5 * ec, 21)[1:]))
    r = _solve(mesh, poisson_ratio=0.0, plane="stress", model=model, residual_stiffness=0.0,
               prescribed_displacement={("left", 0): 0.0, ("bottom", 1): 0.0, ("right", 0): length},
               load_factors=path, **TIGHT)
    assert isinstance(r, PhaseFieldFracture2DResult) and np.allclose(r.load_factor, path)
    envelope = 0.0
    right = mesh.boundary["right"]
    for k, eps in enumerate(path):
        envelope = max(envelope, _homogeneous_damage(model, eps))
        sigma = (1 - envelope) ** 2 * E * eps
        measured = r.reaction_force_per_depth_history[k][right, 0].sum() / (length / 2)
        assert abs(measured - sigma) <= 1e-8 * max(abs(sigma), (9 / 16) * np.sqrt(E * GC / (3 * ELL)) * 1e-6)
        assert np.abs(r.damage_history[k] - envelope).max() <= 1e-8
        assert np.ptp(r.damage_history[k]) <= 1e-10
        if model == "AT1" and eps < ec * (1 - 1e-12) and k < 40:
            assert np.all(r.damage_history[k] == 0.0)
    peak = max(r.reaction_force_per_depth_history[k][right, 0].sum() / (length / 2) for k in range(40))
    closed = (9 / 16) * np.sqrt(E * GC / (3 * ELL)) if model == "AT2" else np.sqrt(3 * E * GC / (8 * ELL))
    assert peak <= closed * (1 + 1e-8)


# ------------------------------------------------------------------------------------------------ G2
_A1, _B1 = 0.059715871789770, 0.470142064105115
_A2, _B2 = 0.797426985353087, 0.101286507323456
_BARY = np.array([[1 / 3, 1 / 3, 1 / 3], [_A1, _B1, _B1], [_B1, _A1, _B1], [_B1, _B1, _A1],
                  [_A2, _B2, _B2], [_B2, _A2, _B2], [_B2, _B2, _A2]])
_W7 = np.array([0.225] + [0.132394152788506] * 3 + [0.125939180544827] * 3)


def _profile(x, model):
    return np.exp(-np.abs(x) / ELL) if model == "AT2" else np.clip(1 - np.abs(x) / (2 * ELL), 0, None) ** 2


def _l2(mesh, d, model):
    q = mesh.nodes[mesh.triangles]
    area = 0.5 * np.abs((q[:, 1, 0] - q[:, 0, 0]) * (q[:, 2, 1] - q[:, 0, 1])
                        - (q[:, 2, 0] - q[:, 0, 0]) * (q[:, 1, 1] - q[:, 0, 1]))
    points = np.einsum("qk,tkd->tqd", _BARY, q)
    dh = np.einsum("qk,tk->tq", _BARY, d[mesh.triangles])
    return np.sqrt((area[:, None] * _W7 * (dh - _profile(points[..., 0], model)) ** 2).sum() / area.sum())


def _strip_run(model, cells):
    c = ELL / cells
    base = rectangle_mesh(20 * ELL, 4 * ELL, 20 * cells, 4 * cells)
    mesh = Mesh(base.nodes - [10 * ELL, 0], base.triangles, base.boundary, base.boundary_edges)
    crack = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0, atol=1e-9 * c, rtol=0))
    held = {(int(n), comp): 0.0 for n in range(len(mesh.nodes)) for comp in (0, 1)}
    r = _solve(mesh, model=model, residual_stiffness=0.0, prescribed_displacement=held, load_factors=[1.0],
               prescribed_damage={int(n): 1.0 for n in crack}, **TIGHT)
    d = r.damage
    linf = float(np.abs(d - _profile(mesh.nodes[:, 0], model)).max())
    return linf, _l2(mesh, d, model), r.fracture_energy_per_depth[-1] / (GC * 4 * ELL) - 1


@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_g2_optimal_profile_and_surface_energy(model):
    runs = {k: _strip_run(model, k) for k in (8, 16, 32)}
    assert runs[16][0] <= 2e-2
    order = np.log2(runs[8][1] / runs[32][1]) / 2
    assert order >= (1.8 if model == "AT2" else 1.3), order
    assert abs(runs[8][2]) <= 0.05


# ------------------------------------------------------------------------------------------------ G5
def _patch():
    return rectangle_mesh(ELL / 2, ELL / 2, 2, 2)


def _patch_damage(model, split, strains, **kw):
    mesh = _patch()
    out = []
    d_hist = None
    for strain in strains:
        r = _solve(mesh, model=model, split=split, residual_stiffness=0.0, prescribed_displacement=affine(mesh, strain),
                   load_factors=[1.0], initial_damage=d_hist, **TIGHT, **kw)
        d_hist = r.damage.copy()
        out.append((r.damage.copy(), r.stress.mean(axis=0)))
    return out


def _vd_closed(model, e, kind):
    lam, mu = E * NU / ((1 + NU) * (1 - 2 * NU)), E / (2 * (1 + NU))
    k = lam + 2 * mu / 3
    psi_p = 2 / 3 * mu * e ** 2
    if model == "AT2":
        d = 2 * psi_p / (2 * psi_p + GC / ELL)
    else:
        d = 0.0 if 2 * psi_p <= 3 * GC / (8 * ELL) else 1 - 3 * GC / (16 * ELL * psi_p)
    if kind == "equibiaxial":
        tr, dev = -2 * e, np.array([-e / 3, -e / 3])
    else:
        tr, dev = -e, np.array([-2 * e / 3, e / 3])
    sxx_yy = (1 - d) ** 2 * 2 * mu * dev + k * tr
    return d, sxx_yy


@pytest.mark.parametrize("model", ["AT2", "AT1"])
@pytest.mark.parametrize("kind", ["equibiaxial", "oedometric"])
def test_g5_compression_with_the_splits(model, kind):
    ec = np.sqrt(3 * GC / (8 * E * ELL))
    es = np.linspace(0, 10 * ec, 11)[1:]
    strains = [(-e, -e, 0.0) if kind == "equibiaxial" else (-e, 0.0, 0.0) for e in es]
    for d, _ in _patch_damage(model, "spectral", strains):
        assert d.max() <= 1e-12
    envelope = 0.0
    for e, (d, stress) in zip(es, _patch_damage(model, "volumetric-deviatoric", strains)):
        closed, sigma = _vd_closed(model, e, kind)
        envelope = max(envelope, closed)
        assert np.abs(d - envelope).max() <= 1e-8 * max(envelope, 1.0)
        assert np.abs(stress[[0, 1], [0, 1]] - sigma).max() <= 1e-8 * np.abs(sigma).max()


@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_g5c_without_a_split_compression_damages_as_tension(model):
    ec = np.sqrt(3 * GC / (8 * E * ELL))
    es = np.linspace(0, 10 * ec, 11)[1:]
    comp = _patch_damage(model, "none", [(-e, 0.0, 0.0) for e in es])
    tens = _patch_damage(model, "none", [(e, 0.0, 0.0) for e in es])
    assert max(d.max() for d, _ in comp) > 0.5
    for (dc, _), (dt, _) in zip(comp, tens):
        assert np.abs(dc - dt).max() <= 1e-10


# ------------------------------------------------------------------------------------------------ G12
def _random_strains(rng, count, scale=1e-3):
    out = []
    while len(out) < count:
        s = rng.normal(size=3) * scale
        tr = s[0] + s[1]
        m, r = tr / 2, np.hypot((s[0] - s[1]) / 2, s[2] / 2)
        size = np.abs(s).max()
        if min(abs(tr), abs(m + r), abs(m - r), 2 * r) > 1e-3 * size:
            out.append(s)
    return np.array(out)


def _material(d, strain, split, part):
    psi_p, psi_m, sig_p, sig_m, c_p, c_m = energy_density(strain[None], youngs_modulus=E, poisson_ratio=NU,
                                                          plane="strain", split=split)
    g = (1 - d) ** 2
    return {"energy": g * psi_p[0] + psi_m[0], "stress": g * sig_p[0] + sig_m[0],
            "tangent": g * c_p[0] + c_m[0]}[part]


def _check_derivatives(strain, split, d):
    h = 1e-7 * np.abs(strain).max()
    stress = _material(d, strain, split, "stress")
    tangent = _material(d, strain, split, "tangent")
    fd_s, fd_t = np.zeros(3), np.zeros((3, 3))
    for j in range(3):
        step = np.zeros(3)
        step[j] = h
        fd_s[j] = (_material(d, strain + step, split, "energy") - _material(d, strain - step, split, "energy")) / (2 * h)
        fd_t[:, j] = (_material(d, strain + step, split, "stress") - _material(d, strain - step, split, "stress")) / (2 * h)
    assert np.all(np.isfinite(stress)) and np.all(np.isfinite(tangent))
    assert np.abs(stress - fd_s).max() <= 1e-6 * np.abs(stress).max()
    assert np.abs(tangent - fd_t).max() <= 1e-6 * np.abs(tangent).max()


@pytest.mark.parametrize("split", ["none", "volumetric-deviatoric", "spectral"])
@pytest.mark.parametrize("d", [0.0, 0.3, 0.9])
def test_g12a_stress_and_tangent_are_the_energy_derivatives(split, d):
    for strain in _random_strains(np.random.default_rng(20261222), 20):
        _check_derivatives(strain, split, d)


@pytest.mark.parametrize("split", ["none", "volumetric-deviatoric", "spectral"])
@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_g12b_nearly_equal_principal_strains(split, sign):
    for theta in (0.0, 0.3, 1.1):
        rot = np.array([[np.cos(theta), -np.sin(theta)], [np.sin(theta), np.cos(theta)]])
        eps = rot @ np.diag([sign * 1e-3 * (1 + 1e-9), sign * 1e-3]) @ rot.T
        strain = np.array([eps[0, 0], eps[1, 1], 2 * eps[0, 1]])
        for d in (0.0, 0.3, 0.9):
            _check_derivatives(strain, split, d)


# ------------------------------------------------------------------------------------------------ G8
def test_g8a_a_mesh_too_coarse_for_the_length_scale_is_refused():
    mesh = rectangle_mesh(4 * ELL, 4 * ELL, 10, 10)        # cell 0.4 l, longest edge 0.57 l
    with pytest.raises(ValueError, match="too coarse"):
        _solve(mesh, prescribed_displacement={("left", 0): 0.0, ("bottom", 1): 0.0}, load_factors=[1.0])


def test_g8b_damage_in_a_coarse_region_warns():
    xs = graded(0.0, 8 * ELL, 0.0, 0.5 * ELL, ELL / 8, 0.6 * ELL)
    mesh = tensor_mesh(xs, np.linspace(0, ELL / 4, 3))
    length = xs[-1]
    ec = _critical_strain("AT2")
    with pytest.warns(PhaseFieldResolutionWarning) as caught:
        r = _solve(mesh, poisson_ratio=0.0, plane="stress", prescribed_displacement={
            ("left", 0): 0.0, ("bottom", 1): 0.0, ("right", 0): length}, load_factors=[ec, 2 * ec])
    messages = [str(w.message) for w in caught if isinstance(w.message, PhaseFieldResolutionWarning)]
    assert any("damaged triangle" in m for m in messages)
    # the uniform bar can break anywhere, so the coarse region is among the largest driving forces from the start
    assert "driving force" in messages[0] and "load factor" in messages[0]
    assert r.resolution.max() > 0.5


def _notched_plate(fine_at_tip):
    """[0, 16 l] x [-8 l, 8 l], damage held at 1 on the grid line nearest y = 0 for x <= 6 l, the top pulled a little: the mesh is fine
    (l/4) along the crack and around the tip, or fine far from it with cells of 0.8 l at the tip."""
    if fine_at_tip:
        xs = graded(0.0, 16 * ELL, 0.0, 8 * ELL, ELL / 4, 0.8 * ELL)
        ys = graded(-8 * ELL, 8 * ELL, -2 * ELL, 2 * ELL, ELL / 4, 0.8 * ELL)
    else:
        xs = graded(0.0, 16 * ELL, 13 * ELL, 16 * ELL, ELL / 4, 0.8 * ELL)
        ys = graded(-8 * ELL, 8 * ELL, 6 * ELL, 8 * ELL, ELL / 4, 0.8 * ELL)
    mesh = tensor_mesh(xs, ys)
    y0 = ys[np.argmin(np.abs(ys))]                       # the grid line nearest the middle
    crack = np.flatnonzero(np.isclose(mesh.nodes[:, 1], y0, atol=1e-9 * ELL) & (mesh.nodes[:, 0] <= 6 * ELL * (1 + 1e-9)))
    assert len(crack) > 3
    return mesh, dict(prescribed_damage={int(n): 1.0 for n in crack}, load_factors=[1.0],
                      prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): 1e-7})


def test_a_load_step_that_raises_the_load_and_runs_the_crack_far_warns():
    mesh, kw = _notched_plate(fine_at_tip=True)
    kw["prescribed_displacement"][("top", 1)] = 4e-5              # a crack run of about 17 l in one step
    with pytest.warns(Warning) as caught:              # also the coarse damaged triangles of the run-away band
        _solve(mesh, **kw)
    jumps = [w.message for w in caught if isinstance(w.message, PhaseFieldLoadStepWarning)]
    assert len(jumps) == 1 and jumps[0].step_indices == [0] and jumps[0].load_factors == [1.0]
    assert "the crack grew by about" in str(jumps[0])
    kw["prescribed_displacement"][("top", 1)] = 1e-5              # below the onset: the band forms, no crack grows
    with warnings.catch_warnings():
        warnings.simplefilter("error", PhaseFieldLoadStepWarning)
        _solve(mesh, **kw)


def test_a_coarse_crack_tip_warns_at_the_first_step_and_a_fine_one_does_not():
    coarse, kw = _notched_plate(fine_at_tip=False)
    with pytest.warns(PhaseFieldResolutionWarning) as caught:
        r = _solve(coarse, **dict(kw, load_factors=[0.5, 1.0]))
    resolution = [w.message for w in caught if isinstance(w.message, PhaseFieldResolutionWarning)]
    # one warning for the run, listing its steps and naming both the coarse damaged triangles of the held crack and
    # the coarse tip
    assert len(resolution) == 1 and resolution[0].step_indices == [0, 1] and resolution[0].load_factors == [0.5, 1.0]
    assert "damaged triangle" in str(resolution[0]) and "largest damage driving force" in str(resolution[0])
    assert str(resolution[0]).startswith("load factors [0.5, 1.0]: ")
    assert r.damage.max() == 1.0 and np.sort(r.damage)[-len(kw["prescribed_damage"]) - 1] < 0.5   # no crack grown
    fine, kw = _notched_plate(fine_at_tip=True)
    with warnings.catch_warnings():
        warnings.simplefilter("error", PhaseFieldResolutionWarning)
        _solve(fine, **kw)


# ------------------------------------------------------------------------------------------------ refusals
@pytest.mark.parametrize("kwargs, error, text", [
    ({"length_scale": 0.0}, ValueError, "length_scale"),
    ({"critical_energy_release_rate": -1.0}, ValueError, "critical_energy_release_rate"),
    ({"residual_stiffness": 0.02}, ValueError, "residual_stiffness"),
    ({"model": "AT3"}, ValueError, "model"),
    ({"split": "rankine"}, ValueError, "split"),
    ({"plane": "stress", "split": "spectral"}, ValueError, "plane stress"),
    ({"prescribed_damage": {0: 1.5}}, ValueError, "prescribed_damage"),
    ({"initial_damage": np.full(25, 2.0)}, ValueError, "initial_damage"),
    ({"damage_tolerance": 0.0}, ValueError, "damage_tolerance"),
    ({"staggered_iteration_limit": 0}, ValueError, "staggered_iteration_limit"),
    ({"staggered_scheme": "bfgs"}, ValueError, "staggered_scheme"),
    ({"youngs_modulus": "210 GPa"}, TypeError, "SI numbers"),
    ({"load_factors": []}, ValueError, "load_factors"),
])
def test_invalid_input_is_refused(kwargs, error, text):
    mesh = rectangle_mesh(ELL, ELL, 4, 4)
    options = dict(prescribed_displacement={("left", 0): 0.0, ("bottom", 1): 0.0}, load_factors=[1.0])
    options.update(kwargs)
    with pytest.raises(error, match=text):
        _solve(mesh, **options)


def test_two_damage_values_for_a_node_and_a_non_mesh_are_refused():
    mesh = rectangle_mesh(ELL, ELL, 4, 4)
    with pytest.raises(ValueError, match="two damage values"):
        _solve(mesh, prescribed_displacement={("left", 0): 0.0, ("bottom", 1): 0.0}, load_factors=[1.0],
               prescribed_damage={"left": 1.0, 0: 0.5})
    with pytest.raises(TypeError):
        _solve(object(), prescribed_displacement={}, load_factors=[1.0])


def test_the_staggered_limit_raises_with_the_last_converged_state():
    length = ELL / 2
    mesh = rectangle_mesh(length, length / 2, 4, 2)
    ec = _critical_strain("AT2")
    with pytest.raises(PhaseFieldConvergenceError) as info:
        # a homogeneous bar needs two staggered iterations per step; one is not enough
        _solve(mesh, poisson_ratio=0.0, plane="stress", prescribed_displacement={
            ("left", 0): 0.0, ("bottom", 1): 0.0, ("right", 0): length}, load_factors=[ec, 2 * ec],
            staggered_iteration_limit=1)
    assert info.value.step_index == 0 and info.value.load_factor == 0.0
    assert info.value.damage.shape == (len(mesh.nodes),) and np.all(info.value.damage == 0)


def test_the_result_units():
    mesh = rectangle_mesh(ELL / 2, ELL / 4, 4, 2)
    r = _solve(mesh, prescribed_displacement={("left", 0): 0.0, ("bottom", 1): 0.0, ("right", 0): 1e-7},
               load_factors=[1.0])
    assert r.units["fracture_energy_per_depth"] == "J/m" and r.units["damage"] == "1"
    assert r.stress.shape == (len(mesh.triangles), 2, 2) and r.model == "AT2" and r.split == "none"
    assert r.staggered_scheme == "over-relaxed" and r.units["staggered_rejected_moves"] == "1"
    assert r.staggered_rejected_moves.shape == (1,) and r.staggered_rejected_moves.dtype.kind == "i"


# ------------------------------------------------------------------------- staggered schemes
@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_the_over_relaxed_default_reaches_the_state_of_alternate_minimisation(model):
    """The edge-cracked plate at 0.9 of its Griffith displacement (l/a = 0.2, the crack grows stably before onset):
    the two schemes at tight tolerances give the same damage and reaction; over-relaxation takes fewer iterations,
    and plain alternate minimisation rejects nothing."""
    ell = 0.2 * cases.PLATE_A
    mesh, c, held = cases.plate_case(ell)
    u_c, _ = cases.griffith_displacement(ell, 1.14)
    tight = dict(damage_tolerance=1e-8, energy_tolerance=1e-12)
    runs = {scheme: cases._solve(mesh, ell, model=model, prescribed_damage=held, load_factors=[1.0], staggered_scheme=scheme,
                           prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): 0.9 * u_c},
                           **tight)
            for scheme in ("alternate", "over-relaxed")}
    alt, over = runs["alternate"], runs["over-relaxed"]
    top = mesh.boundary["top"]
    assert alt.damage.max() > 0.5 and alt.staggered_rejected_moves[0] == 0
    assert np.abs(over.damage - alt.damage).max() <= 1e-6
    reaction = [r.reaction_force_per_depth_history[-1][top, 1].sum() for r in (alt, over)]
    assert abs(reaction[1] - reaction[0]) <= 1e-6 * abs(reaction[0])
    assert over.staggered_iterations[0] < alt.staggered_iterations[0]
    assert over.staggered_scheme == "over-relaxed" and alt.staggered_scheme == "alternate"


# ------------------------------------------------------------------ held, reloaded and reversed loads
@pytest.mark.parametrize("model", ["AT1", "AT2"])
@pytest.mark.parametrize("path", [[1, 1], [1, 0.5, 1], [1, 0, 1], [1, -1]])
def test_a_held_reloaded_or_reversed_uniform_bar_keeps_its_damage(model, path):
    """A uniform bar loaded to e = sqrt(Gc / (E l)) (plane strain, rollers) and then held, reloaded exactly or
    reversed: psi+ returns to its earlier maximum, so d stays on its lower bound with a gradient at rounding
    level. The damage is the closed form of the first step at every step (AT2: 1 / (2 - nu^2), AT1:
    1 - 3 (1 - nu^2) / 8), and no step raises."""
    ell = 1e-3
    mesh = rectangle_mesh(4 * ell, 2 * ell, 20, 10)
    corner = int(np.argmin(np.hypot(*mesh.nodes.T)))
    u = 4 * ell * np.sqrt(GC / (E * ell))
    r = solve_phase_field_fracture_2d(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain",
                                      critical_energy_release_rate=GC, length_scale=ell, model=model,
                                      prescribed_displacement={("left", 0): 0.0, (corner, 1): 0.0, ("right", 0): u},
                                      load_factors=path)
    expected = 1 / (2 - NU ** 2) if model == "AT2" else 1 - 3 * (1 - NU ** 2) / 8
    assert expected == pytest.approx({"AT2": 0.52356, "AT1": 0.65875}[model], abs=5e-6)
    for d in r.damage_history:
        assert np.abs(d - expected).max() <= 1e-9
    assert np.all(np.diff(r.damage_history, axis=0) >= 0)


# ------------------------------------------------------------------ a uniform bar stays where it is unstable
def test_a_long_uniform_bar_stays_uniform_without_a_seed_and_breaks_with_one():
    """Limits: alternate minimisation stops at a stationary point; a bar 20 l x 2 l pulled to twice e_c without a
    seed stays uniform (AT2 d = 0.81 everywhere, 22 % of the peak reaction), and initial_damage 0.5 on the
    mid-section localises one crack that breaks it (reaction below 1e-2 of the peak, lower total energy)."""
    ell = 1e-3
    mesh = rectangle_mesh(20 * ell, 2 * ell, 100, 10)
    corner = int(np.argmin(np.hypot(*mesh.nodes.T)))
    right = mesh.boundary["right"]
    e_c = np.sqrt(GC / (E * ell))
    out = {}
    for seed in (False, True):
        start = np.where(np.isclose(mesh.nodes[:, 0], 10 * ell), 0.5, 0.0) if seed else None
        r = solve_phase_field_fracture_2d(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain",
                                          critical_energy_release_rate=GC, length_scale=ell, model="AT2",
                                          initial_damage=start, load_factors=list(np.linspace(0.05, 1, 20)),
                                          prescribed_displacement={("left", 0): 0.0, (corner, 1): 0.0,
                                                                   ("right", 0): 20 * ell * 2 * e_c})
        force = np.array([h[right, 0].sum() for h in r.reaction_force_per_depth_history])
        out[seed] = (abs(force[-1]) / np.abs(force).max(), r.damage,
                     r.strain_energy_per_depth[-1] + r.fracture_energy_per_depth[-1])
    ratio, damage, energy = out[False]
    assert np.ptp(damage) <= 1e-6 and 0.8 <= damage.mean() <= 0.82 and ratio >= 0.2
    seeded_ratio, seeded_damage, seeded_energy = out[True]
    assert seeded_ratio <= 1e-2 and seeded_damage.max() >= 0.99 and seeded_energy < 0.2 * energy


# ------------------------------------------------------------------ a traction past the peak separates the body
@pytest.mark.parametrize("model", ["AT1", "AT2"])
def test_a_traction_past_the_peak_stops_with_the_separation_named(model):
    """Below the peak stress a traction converges with displacements of order e L; past it the uniform bar breaks
    and only the residual stiffness carries the traction (displacements of order L / k): the step is refused
    with PhaseFieldConvergenceError naming the separation, keeping the converged steps."""
    ell = 1e-3
    mesh = rectangle_mesh(4 * ell, 2 * ell, 20, 10)
    corner = int(np.argmin(np.hypot(*mesh.nodes.T)))
    base = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC,
                length_scale=ell, model=model, prescribed_displacement={("left", 0): 0.0, (corner, 1): 0.0})
    held = solve_phase_field_fracture_2d(mesh, traction={"right": (1e8, 0.0)}, load_factors=[0.5, 1.0], **base)
    assert np.abs(held.displacement).max() <= 1e-3 * 4 * ell
    with pytest.raises(PhaseFieldConvergenceError, match="separated under the traction") as err:
        solve_phase_field_fracture_2d(mesh, traction={"right": (1e9, 0.0)}, load_factors=[0.1, 1.0], **base)
    assert err.value.step_index == 1 and err.value.load_factor == 0.1


# ------------------------------------------------------------------ small refusals and a warning
def _small_bar():
    ell = 1e-3
    mesh = rectangle_mesh(4 * ell, 2 * ell, 20, 10)
    base = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC,
                length_scale=ell, load_factors=[1.0],
                prescribed_displacement={("left", 0): 0.0, ("left", 1): 0.0, ("right", 0): 1e-6})
    return mesh, base


def test_a_body_free_to_move_rigidly_or_a_node_in_no_triangle_is_refused_by_name():
    mesh, base = _small_bar()
    one = dict(base, prescribed_displacement={(0, 0): 0.0, (0, 1): 0.0}, traction={"right": (1e6, 0.0)})
    with pytest.raises(ValueError, match="free to move rigidly"):
        solve_phase_field_fracture_2d(mesh, **one)
    lonely = Mesh(np.vstack([mesh.nodes, [[1.0, 1.0]]]), mesh.triangles, mesh.boundary,
                  boundary_edges=mesh.boundary_edges)
    with pytest.raises(ValueError, match="belong to no triangle"):
        solve_phase_field_fracture_2d(lonely, **base)


def test_tolerances_bounds_and_plain_numbers_in_the_messages():
    mesh, base = _small_bar()
    with pytest.raises(ValueError, match="damage_tolerance: a finite number > 0 and at most 1, got 10.0$"):
        solve_phase_field_fracture_2d(mesh, **dict(base, damage_tolerance=10))
    with pytest.raises(ValueError) as err:
        solve_phase_field_fracture_2d(mesh, **dict(base, critical_energy_release_rate=np.float64(-1.0)))
    assert "np.float64" not in str(err.value) and str(err.value).endswith("got -1.0")


def test_prescribed_damage_below_the_initial_damage_is_refused():
    mesh, base = _small_bar()
    start = np.zeros(len(mesh.nodes))
    start[0] = 0.9
    with pytest.raises(ValueError, match="below its initial_damage 0.9; the damage cannot decrease"):
        solve_phase_field_fracture_2d(mesh, initial_damage=start, prescribed_damage={0: 0.2}, **base)


def test_a_length_scale_far_larger_than_the_body_warns():
    mesh, base = _small_bar()
    with pytest.warns(UserWarning, match="500 times the body's smaller extent"):
        solve_phase_field_fracture_2d(mesh, **dict(base, length_scale=1.0))
    with pytest.warns(UserWarning, match="4 times the body's smaller extent.*does not fit"):
        solve_phase_field_fracture_2d(mesh, **dict(base, length_scale=8e-3))
    # the smaller extent decides: the bar is 4 l long but 2 l across, so l = 1e-3 is half of it
    with pytest.warns(UserWarning, match=r"0\.5 times the body's smaller extent.*tanh"):
        solve_phase_field_fracture_2d(mesh, **base)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        fine = rectangle_mesh(4e-3, 2e-3, 40, 20)
        solve_phase_field_fracture_2d(fine, **dict(base, length_scale=4e-4))   # a fifth of the width: no warning


def _cut_off_end(k):
    """A strip 8 l x 2 l held at its left end and pulled in y over its left half (storing most of the energy), with
    a broken row at x = 6 l and a small traction on the piece beyond it."""
    mesh = rectangle_mesh(8 * ELL, 2 * ELL, 32, 8)
    x, y = mesh.nodes.T
    cut = np.flatnonzero(np.isclose(x, 6 * ELL) | np.isclose(x, 6.25 * ELL))
    held = {(int(n), c): 0.0 for n in np.flatnonzero(np.isclose(x, 0.0)) for c in (0, 1)}
    held.update({(int(n), 1): 2e-6 for n in np.flatnonzero(np.isclose(y, 2 * ELL) & (x < 4 * ELL))})
    return mesh, dict(prescribed_damage={int(n): 1.0 for n in cut}, prescribed_displacement=held,
                      traction={"right": (1e5, 0.0)}, load_factors=[0.5, 1.0], residual_stiffness=k)


def test_a_cut_off_piece_on_a_symmetry_line_is_not_held_by_it():
    """The piece beyond the broken row is held in y along the bottom (a symmetry line) but free in x, the direction
    of its traction: it is not held, and it stops."""
    mesh, kw = _cut_off_end(1e-6)
    x, y = mesh.nodes.T
    beyond = np.flatnonzero(np.isclose(y, 0.0) & (x > 6.3 * ELL))
    kw["prescribed_displacement"].update({(int(n), 1): 0.0 for n in beyond})
    with pytest.raises(PhaseFieldConvergenceError, match="separated under the traction"):
        _solve(mesh, **kw)
    # held in x as well, the piece carries the traction through its own support: no stop
    kw["prescribed_displacement"].update({(int(n), 0): 0.0 for n in beyond[:1]})
    _solve(mesh, **kw)


@pytest.mark.parametrize("k", [1e-6, 0.0])
def test_a_cut_off_piece_under_a_traction_stops_beside_a_load_that_stores_more_energy(k):
    mesh, kw = _cut_off_end(k)
    with pytest.raises(PhaseFieldConvergenceError, match="a piece of 63 node.*separated under the traction") as caught:
        _solve(mesh, **kw)
    assert caught.value.step_index == 0 and caught.value.damage.shape == (len(mesh.nodes),)


def test_a_singular_displacement_matrix_names_the_residual_stiffness():
    mesh = rectangle_mesh(8 * ELL, 2 * ELL, 32, 8)
    x = mesh.nodes[:, 0]
    mid = np.flatnonzero(np.isclose(x, 4 * ELL))
    with pytest.raises(PhaseFieldConvergenceError, match="singular.*residual_stiffness 0") as caught:
        _solve(mesh, residual_stiffness=0.0, prescribed_damage={int(n): 1.0 for n in mid}, load_factors=[0.5, 1.0],
               prescribed_displacement={("left", 0): 0.0, ("left", 1): 0.0, ("right", 0): 1e-6})
    assert caught.value.step_index == 0 and caught.value.displacement.shape == (len(mesh.nodes), 2)


@pytest.mark.parametrize("model", ["AT1", "AT2"])
@pytest.mark.parametrize("damage_tolerance", [1e-8, 1e-10])
@pytest.mark.parametrize("path", [[1, 0.5, 1], [1, 0, -1], [0.5, 1, 1]])
def test_a_plate_held_in_y_on_both_sides_follows_reloaded_and_reversed_paths(model, damage_tolerance, path):
    """A plate 4 l x 3 l (plane strain) held in y on both sides and pulled to 0.55 of 4 l sqrt(Gc / (E l)): the
    damage concentrates near the held corners, where boundary nodes carry multipliers below the active-set band.
    With a one-sided band they were freed and caught again from sweep to sweep (an active-set cycle at
    damage_tolerance 1e-10); with the hysteresis band every path converges, and the damage never decreases."""
    ell = 1e-3
    mesh = rectangle_mesh(4 * ell, 3 * ell, 20, 15)
    u = 0.55 * 4 * ell * np.sqrt(GC / (E * ell))
    r = solve_phase_field_fracture_2d(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain",
                                      critical_energy_release_rate=GC, length_scale=ell, model=model,
                                      damage_tolerance=damage_tolerance, load_factors=path,
                                      prescribed_displacement={("left", 0): 0.0, ("left", 1): 0.0,
                                                               ("right", 1): 0.0, ("right", 0): u})
    assert np.all(np.diff(r.damage_history, axis=0) >= 0)
    assert r.damage.max() > 0


def _through_cracked_plate():
    ell = 1e-3
    mesh = rectangle_mesh(4 * ell, 4 * ell, 20, 20)
    ys = np.unique(mesh.nodes[:, 1])
    rows = np.isclose(mesh.nodes[:, 1], ys[10]) | np.isclose(mesh.nodes[:, 1], ys[11])
    base = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC,
                length_scale=ell, prescribed_damage={int(i): 1.0 for i in np.flatnonzero(rows)}, load_factors=[1.0])
    return mesh, base, 4 * ell


@pytest.mark.parametrize("traction", [1e5, 1e6])
def test_a_small_traction_on_a_through_crack_stops_with_the_separation_named(traction):
    """The traction loads the upper half, which reaches the held bottom only through the broken row: the residual
    stiffness alone carries it, however small the displacement (0.011 and 0.11 of the plate before the check)."""
    mesh, base, size = _through_cracked_plate()
    with pytest.raises(PhaseFieldConvergenceError, match="separated under the traction"):
        solve_phase_field_fracture_2d(mesh, prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0},
                                      traction={"top": (0.0, traction)}, **base)


def test_large_prescribed_and_rigid_motions_are_not_a_separation():
    """Without a traction nothing is checked: a through crack opened by a prescribed displacement of 1.2 times the
    plate, and a body moved rigidly by 1.08 times its length, converge."""
    mesh, base, size = _through_cracked_plate()
    r = solve_phase_field_fracture_2d(mesh, prescribed_displacement={
        ("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 0): 0.0, ("top", 1): 1.2 * size}, **base)
    assert np.abs(r.displacement[:, 1]).max() == pytest.approx(1.2 * size)
    bar = rectangle_mesh(4e-3, 2e-3, 20, 10)
    moved = solve_phase_field_fracture_2d(bar, youngs_modulus=E, poisson_ratio=NU, plane="strain",
                                          critical_energy_release_rate=GC, length_scale=1e-3, load_factors=[1.0],
                                          prescribed_displacement={("left", 0): 1.08 * 4e-3, ("left", 1): 0.0,
                                                                   ("right", 0): 1.08 * 4e-3})
    assert np.allclose(moved.displacement[:, 0], 1.08 * 4e-3, rtol=1e-12) and moved.damage.max() == 0


@pytest.mark.parametrize("split", ["volumetric-deviatoric", "spectral"])
def test_a_closed_through_crack_in_compression_carries_the_traction(split):
    """A laterally confined plate with a through crack, compressed by a traction: the closed crack carries the
    load (the reaction equals it) and the residual stiffness carries almost none of the energy: no separation."""
    mesh, base, size = _through_cracked_plate()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_phase_field_fracture_2d(mesh, split=split, traction={"top": (0.0, -7.53e7)},
                                          prescribed_displacement={("bottom", 1): 0.0, ("left", 0): 0.0,
                                                                   ("right", 0): 0.0}, **base)
    reaction = r.reaction_force_per_depth_history[-1][mesh.boundary["bottom"], 1].sum()
    assert reaction == pytest.approx(7.53e7 * size, rel=1e-9)
    # the traction fixes the reaction, but volumetric-deviatoric drops the deviatoric part of the contact, so the
    # displacement across the band is too large: it warns; spectral keeps the contact and is silent
    closing = [w for w in caught if issubclass(w.category, PhaseFieldCrackClosureWarning)]
    assert len(closing) == (1 if split == "volumetric-deviatoric" else 0)


@pytest.mark.parametrize("split, ratio, warns", [("none", (0.0, 1e-3), True),
                                                 ("volumetric-deviatoric", (0.15, 0.3), True),
                                                 ("spectral", (0.75, 0.9), False)])
def test_a_crack_pressed_shut_by_a_displacement_warns_where_the_split_loses_the_contact(split, ratio, warns):
    """Review K1 in 2D: a plate with a through crack and free sides, pressed by a prescribed displacement. The
    reaction against the intact plate: 0 with "none", 0.21 with "volumetric-deviatoric", 0.83 with "spectral"; the
    first two warn PhaseFieldCrackClosureWarning, spectral does not."""
    mesh, base, size = _through_cracked_plate()
    bottom = mesh.boundary["bottom"]
    corner = int(bottom[np.argmin(mesh.nodes[bottom, 0])])
    press = {("bottom", 1): 0.0, (corner, 0): 0.0, ("top", 1): -1e-7}
    intact = {key: value for key, value in base.items() if key != "prescribed_damage"}
    r0 = solve_phase_field_fracture_2d(mesh, split="none", prescribed_displacement=press, **intact)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_phase_field_fracture_2d(mesh, split=split, prescribed_displacement=press, **base)
    measured = (r.reaction_force_per_depth_history[-1][bottom, 1].sum()
                / r0.reaction_force_per_depth_history[-1][bottom, 1].sum())
    assert ratio[0] <= measured <= ratio[1], measured
    closing = [w for w in caught if issubclass(w.category, PhaseFieldCrackClosureWarning)]
    assert len(closing) == int(warns)
    if warns:
        assert "pressed shut" in str(closing[0].message) and "spectral" in str(closing[0].message)
        assert "residual_stiffness 1e-4" in str(closing[0].message)


@pytest.mark.parametrize("split", ["volumetric-deviatoric", "spectral"])
def test_a_side_held_crack_pressed_shut_warns_with_volumetric_deviatoric(split):
    """Review B1: a 1 x 1 mm plate with a through crack, its sides held, pressed uniformly; one punch-free case
    where the earlier strain-scale rule stayed silent. Volumetric-deviatoric carries 0.92 of the intact reaction
    and warns; spectral carries it all and is silent."""
    ell, mm = 5e-5, 1e-3
    mesh = rectangle_mesh(mm, mm, 80, 80)
    x, y = mesh.nodes.T
    ys = np.unique(y)
    j = int(np.argmin(np.abs(ys - 0.5 * mm)))
    held = {int(i): 1.0 for i in np.flatnonzero(np.isclose(y, ys[j]) | np.isclose(y, ys[j + 1]))}
    press = {("bottom", 1): 0.0, ("left", 0): 0.0, ("right", 0): 0.0, ("top", 1): -1e-7}
    base = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC, length_scale=ell,
                load_factors=[1.0], prescribed_displacement=press)
    bottom = mesh.boundary["bottom"]
    r0 = solve_phase_field_fracture_2d(mesh, split="none", **base)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_phase_field_fracture_2d(mesh, split=split, prescribed_damage=held, **base)
    ratio = (r.reaction_force_per_depth_history[-1][bottom, 1].sum()
             / r0.reaction_force_per_depth_history[-1][bottom, 1].sum())
    closing = [w for w in caught if issubclass(w.category, PhaseFieldCrackClosureWarning)]
    if split == "spectral":
        assert ratio == pytest.approx(1.0, abs=2e-3) and not closing
    else:
        assert 0.9 < ratio < 0.95 and len(closing) == 1


def test_a_cut_off_piece_on_rollers_loaded_across_them_and_a_pressed_crack_at_k_0_converge():
    """Review R1: a piece whose rollers hold the direction of its traction is in equilibrium (no stop); and with
    residual_stiffness 0 a crack pressed shut (spectral) converges without a stop."""
    mesh, kw = _cut_off_end(1e-6)
    x, y = mesh.nodes.T
    beyond = np.flatnonzero(np.isclose(y, 0.0) & (x > 6.3 * ELL))
    kw["prescribed_displacement"].update({(int(n), 1): 0.0 for n in beyond})
    kw["traction"] = {"right": (0.0, 1e5)}
    r = _solve(mesh, **kw)
    right = mesh.boundary["right"]
    assert np.abs(r.displacement[right]).max() < 1e-6        # the end piece barely moves (1.9e-4 l in the review)
    plate, base, size = _through_cracked_plate()
    r = solve_phase_field_fracture_2d(plate, **dict(base, residual_stiffness=0.0), split="spectral",
                                      traction={"top": (0.0, -7.53e7)},
                                      prescribed_displacement={("bottom", 1): 0.0, ("left", 0): 0.0, ("right", 0): 0.0})
    assert r.reaction_force_per_depth_history[-1][plate.boundary["bottom"], 1].sum() == pytest.approx(7.53e7 * size,
                                                                                                       rel=1e-9)


def test_uniform_at2_damage_below_the_peak_is_not_a_crack_growth():
    """Review R2: AT2 damages from zero load; uniform damage of about 0.16 before the peak is not a crack and does
    not warn PhaseFieldLoadStepWarning, however large the body."""
    ell = 1e-4
    mesh = rectangle_mesh(20 * ell, 20 * ell, 80, 80)
    ec = np.sqrt(GC / (3 * E * ell))                           # the AT2 strain scale of this length scale
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_phase_field_fracture_2d(mesh, youngs_modulus=E, poisson_ratio=0.0, plane="stress",
                                          critical_energy_release_rate=GC, length_scale=ell, residual_stiffness=0.0,
                                          prescribed_displacement={("left", 0): 0.0, ("bottom", 1): 0.0,
                                                                   ("right", 0): 20 * ell},
                                          load_factors=[0.8 * ec])
    assert 0.1 < r.damage.mean() < 0.3 and np.ptp(r.damage) < 1e-8          # diffuse and uniform
    assert not [w for w in caught if issubclass(w.category, PhaseFieldLoadStepWarning)]


@pytest.mark.parametrize("traction", [1e5, 1e6])
def test_a_crack_mouth_on_the_loaded_side_is_not_a_separation(traction):
    """An edge crack whose mouth nodes lie on the edge that carries a small traction: the body is intact around
    the crack, so the step converges (the topological check took the broken mouth nodes for a separated part)."""
    mesh, base, size = _through_cracked_plate()
    ys = np.unique(mesh.nodes[:, 1])
    rows = np.isclose(mesh.nodes[:, 1], ys[10]) | np.isclose(mesh.nodes[:, 1], ys[11])
    mouth = {int(i): 1.0 for i in np.flatnonzero(rows & (mesh.nodes[:, 0] <= 0.3 * size + 1e-12))}
    r = solve_phase_field_fracture_2d(mesh, **dict(base, prescribed_damage=mouth), traction={"left": (-traction, 0.0)},
                                      prescribed_displacement={("right", 0): 0.0, ("right", 1): 0.0})
    assert r.damage.max() == 1.0 and np.abs(r.displacement).max() < 1e-3 * size


def test_a_free_sided_volumetric_deviatoric_band_names_why_the_displacement_solve_failed():
    """With free sides, a fully broken band under the volumetric-deviatoric split keeps only volumetric
    compression and cannot pass a uniaxial traction: the displacement Newton step fails, and the message says so."""
    mesh, base, size = _through_cracked_plate()
    with pytest.raises(PhaseFieldConvergenceError, match="fully broken band with split 'volumetric-deviatoric' "
                                                         "keeps only volumetric compression"):
        solve_phase_field_fracture_2d(mesh, split="volumetric-deviatoric", traction={"top": (0.0, -7.53e7)},
                                      prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0}, **base)


def test_a_spectral_newton_stall_advises_a_residual_stiffness_of_1e_4():
    """Review F1: an opened oblique crack held broken stalls the spectral displacement solve with k = 1e-6; the error
    advises residual_stiffness 1e-4, which converges."""
    ell = 1e-3
    mesh = rectangle_mesh(4 * ell, 4 * ell, 20, 20)
    x, y = mesh.nodes.T
    bottom = mesh.boundary["bottom"]
    corner = int(bottom[np.argmin(x[bottom])])
    held = {int(i): 1.0 for i in np.flatnonzero(np.abs(y - x) <= 0.75 * 4 * ell / 20)}
    arguments = dict(youngs_modulus=210e9, poisson_ratio=0.3, plane="strain", critical_energy_release_rate=2.7e3,
                     length_scale=ell, load_factors=[1.0], split="spectral", prescribed_damage=held,
                     prescribed_displacement={("bottom", 1): 0.0, (corner, 0): 0.0, ("top", 1): 1e-7})
    with pytest.raises(PhaseFieldConvergenceError, match="residual_stiffness 1e-4"):
        solve_phase_field_fracture_2d(mesh, **arguments)
    solve_phase_field_fracture_2d(mesh, residual_stiffness=1e-4, **arguments)


def _review_plate(width, jitter=0.0):
    """The re-review's plates: 0.05 mm length scale, h = 1/80 mm, inner nodes moved at random (seed 0)."""
    h = 1e-3 / 80
    mesh = rectangle_mesh(width, 1e-3, round(width / h), 80)
    if jitter:
        p = mesh.nodes.copy()
        inner = (p[:, 0] > 1e-12) & (p[:, 0] < width - 1e-12) & (p[:, 1] > 1e-12) & (p[:, 1] < 1e-3 - 1e-12)
        p[inner] += np.random.default_rng(0).uniform(-jitter, jitter, (int(inner.sum()), 2)) * h
        mesh = Mesh(p, mesh.triangles, mesh.boundary, mesh.boundary_edges)
    return mesh, h


def _row(mesh, h, x0, x1, y):
    """One broken element row: the nodes within h/2 of the lines y and y + h from x0 to x1."""
    x, yy = mesh.nodes.T
    near = (x >= x0 - 1e-12) & (x <= x1 + 1e-12) & ((np.abs(yy - y) <= 0.5001 * h) | (np.abs(yy - y - h) <= 0.5001 * h))
    return {int(i): 1.0 for i in np.flatnonzero(near)}


def _review_run(mesh, held, pd, split):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_phase_field_fracture_2d(mesh, youngs_modulus=210e9, poisson_ratio=0.3, plane="strain",
                                          critical_energy_release_rate=2.7e3, length_scale=0.05e-3, split=split,
                                          load_factors=[1.0], prescribed_displacement=pd, prescribed_damage=held,
                                          residual_stiffness=1e-4 if split == "spectral" else 1e-6)
    names = {w.category for w in caught}
    return r, PhaseFieldCrackClosureWarning in names, PhaseFieldBandLockingWarning in names


def test_a_closing_crack_beside_a_loaded_part_warns():
    """Re-review B1: energy stored elsewhere does not hide a closing crack. A 1.25 mm plate held in a middle column,
    its left top pulled 1 um, its right top (with an inner 0.45 mm crack) pressed 0.01 um: split "none" carries 0.69
    of the intact reaction there and warns; the share is taken against the energy near the crack."""
    mesh, h = _review_plate(1.25e-3)
    x, y = mesh.nodes.T
    pd = {}
    for i in np.flatnonzero(y < 1e-12):
        pd[(int(i), 0)] = pd[(int(i), 1)] = 0.0
    for i in np.flatnonzero((x > 0.55e-3) & (x < 0.65e-3)):
        pd[(int(i), 0)] = pd[(int(i), 1)] = 0.0
    right = np.flatnonzero((y > 1e-3 - 1e-12) & (x > 0.7e-3))
    pd.update({(int(i), 1): 1e-6 for i in np.flatnonzero((y > 1e-3 - 1e-12) & (x < 0.5e-3))})
    pd.update({(int(i), 1): -1e-8 for i in right})
    intact = _review_run(mesh, None, pd, "none")[0]
    r, closing, locking = _review_run(mesh, _row(mesh, h, 0.75e-3, 1.2e-3, 0.5e-3), pd, "none")
    ratio = (r.reaction_force_per_depth_history[-1][right, 1].sum()
             / intact.reaction_force_per_depth_history[-1][right, 1].sum())
    assert 0.6 < ratio < 0.75, ratio
    assert closing and not locking


def test_an_opened_and_slid_crack_locks_where_the_split_keeps_a_traction():
    """Re-review B1 and B3 on an irregular mesh: a through crack opened 1 um and slid 3 um. Split "none" carries the
    near-zero normal force and is silent; "volumetric-deviatoric" and "spectral" keep a compressive traction across
    the open band (a pressing force where the crack is open) and warn PhaseFieldBandLockingWarning. Spectral does not
    warn closing; volumetric-deviatoric also does, from single kinked triangles (registered, not met)."""
    mesh, h = _review_plate(1e-3, jitter=0.2)
    pd = {("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 0): 3e-6, ("top", 1): 1e-6}
    held = _row(mesh, h, 0.0, 1e-3, 0.5e-3)
    top = mesh.boundary["top"]
    force = {}
    for split in ("none", "volumetric-deviatoric", "spectral"):
        r, closing, locking = _review_run(mesh, held, pd, split)
        force[split] = r.reaction_force_per_depth_history[-1][top, 1].sum()
        assert closing == (split == "volumetric-deviatoric"), split          # the vd closing: a known miss
        assert locking == (split != "none"), split
    assert 0 < force["none"] < 30 and force["volumetric-deviatoric"] < -1000 and force["spectral"] < -10000, force


def test_a_sheared_and_pressed_crack_locks_with_spectral():
    """Re-review B3: a through crack sheared 0.1 um and pressed 0.001 um. Spectral carries 9 times the intact normal
    force (its band keeps the shear) and warns PhaseFieldBandLockingWarning; "none" loses the contact and warns
    PhaseFieldCrackClosureWarning."""
    mesh, h = _review_plate(1e-3)
    bottom = mesh.boundary["bottom"]
    corner = int(bottom[np.argmin(mesh.nodes[bottom, 0])])
    pd = {("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 0): 1e-7, ("top", 1): -1e-9}
    held = _row(mesh, h, 0.0, 1e-3, 0.5e-3)
    top = mesh.boundary["top"]
    intact = _review_run(mesh, None, pd, "none")[0].reaction_force_per_depth_history[-1][top, 1].sum()
    r, closing, locking = _review_run(mesh, held, pd, "spectral")
    assert r.reaction_force_per_depth_history[-1][top, 1].sum() / intact > 5
    assert locking and not closing
    _r, closing, locking = _review_run(mesh, held, pd, "none")
    assert closing and not locking


def test_a_crack_open_at_one_end_and_closed_and_sliding_at_the_other_meets_both_warnings():
    """Re-review: a through crack whose top is slid 0.1 um, lifted 0.1 um at its left end and pressed 0.01 um at its
    right end. Split "none" loses the contact where it is pressed and warns closing; spectral keeps it, but its band
    shears and it warns locking instead."""
    mesh, h = _review_plate(1e-3)
    x, y = mesh.nodes.T
    pd = {}
    for i in np.flatnonzero(y < 1e-12):
        pd[(int(i), 0)] = pd[(int(i), 1)] = 0.0
    for i in np.flatnonzero(y > 1e-3 - 1e-12):
        pd[(int(i), 0)] = 1e-7
        pd[(int(i), 1)] = 1e-7 if x[i] < 0.3e-3 else (-1e-8 if x[i] > 0.7e-3 else 0.0)
    held = _row(mesh, h, 0.0, 1e-3, 0.5e-3)
    _r, closing, locking = _review_run(mesh, held, pd, "none")
    assert closing and not locking
    _r, closing, locking = _review_run(mesh, held, pd, "spectral")
    assert locking and not closing


def test_an_open_sheared_crack_warns_where_spectral_is_too_stiff():
    """Re-review F1 (amendment 4): an edge crack of half the width, its top moved 0.1 um in x and in y. The crack is
    open, so split "none" with the same damage is the reference; spectral's reaction is 11 % above it (in the norm
    over the prescribed degrees of freedom) and warns PhaseFieldBandLockingWarning with the percentage;
    volumetric-deviatoric is within 1 % and silent."""
    h = 0.016e-3
    mesh = rectangle_mesh(1e-3, 1e-3, 62, 62)
    x, y = mesh.nodes.T
    held = {int(i): 1.0 for i in np.flatnonzero((x <= 0.5e-3 + 0.75 * h) & (np.abs(y - 0.5e-3) <= 0.75 * h))}
    pd = {}
    for i in mesh.boundary["bottom"]:
        pd[(int(i), 0)] = pd[(int(i), 1)] = 0.0
    for i in mesh.boundary["top"]:
        pd[(int(i), 0)] = pd[(int(i), 1)] = 1e-7
    for split, warns in (("spectral", True), ("volumetric-deviatoric", False)):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            solve_phase_field_fracture_2d(mesh, youngs_modulus=210e9, poisson_ratio=0.3, plane="strain",
                                          critical_energy_release_rate=2.7e3, length_scale=0.05e-3, split=split,
                                          load_factors=[1.0], prescribed_displacement=pd, prescribed_damage=held,
                                          residual_stiffness=1e-4)
        stiff = [str(w.message) for w in caught if issubclass(w.category, PhaseFieldBandLockingWarning)
                 and "differs by" in str(w.message)]
        assert bool(stiff) == warns, (split, stiff)
        if warns:
            assert "split 'none' with the same damage" in stiff[0]


def test_n6_the_open_crack_energy_measure_sees_a_stiffness_the_top_force_does_not():
    """Amendment 4b, N6 (a test of the measure, not of the 5 % warning): a 1 mm block in plane strain with an edge crack
    to half the width (l = 0.1 mm, spectral, k = 1e-4). Top and bottom move by +-1/2 U (m + 1 - 2 x / 1 mm) in y with
    x held, so the lateral force is zero by symmetry and the opening runs linearly from m + 1 (the crack's mouth) to
    m - 1 (U = 0.1 um). At m = 0.140625, found by bisection, the top force of spectral is within 1e-3 of split "none"
    with the same damage (6.0e-4), the moment differs by 1.8 % and the energy measure D by 1.98 %; no node is in
    contact."""
    import galerkin.phase_field_fracture2d as pf
    from galerkin.phase_field_fracture2d import PhaseFieldBody, _dirichlet, solve_displacement
    mm, u, ell, mean = 1e-3, 1e-7, 0.1e-3, 0.140625
    mesh = rectangle_mesh(mm, mm, 40, 40)
    x, y = mesh.nodes.T
    held = {int(i): 1.0 for i in np.flatnonzero((x <= 0.5 * mm + 1e-12) & (np.abs(y - 0.5 * mm) <= 0.75 * mm / 40))}
    top, bottom = mesh.boundary["top"], mesh.boundary["bottom"]
    pd = {}
    for side, sign in ((top, 1.0), (bottom, -1.0)):
        for i in side:
            pd[(int(i), 0)] = 0.0
            pd[(int(i), 1)] = sign * 0.5 * u * (mean + 1 - 2 * x[i] / mm)
    kw = dict(youngs_modulus=210e9, poisson_ratio=0.3, plane="strain", critical_energy_release_rate=2.7e3,
              length_scale=ell, residual_stiffness=1e-4)
    r = solve_phase_field_fracture_2d(mesh, split="spectral", load_factors=[1.0], prescribed_displacement=pd,
                                      prescribed_damage=held, **kw)
    checks = list(pf._OPEN_CRACK_CHECKS)
    assert len(checks) == 1 and checks[0]["contact"] < 1e-12, checks
    # split "none" with the run's damage, as the engine's reference solve
    reference = PhaseFieldBody(mesh, kw["youngs_modulus"], kw["poisson_ratio"], "strain", "none",
                               kw["critical_energy_release_rate"], ell, "AT2", kw["residual_stiffness"])
    fixed, values = _dirichlet(pd, mesh)
    _u, state = solve_displacement(reference, r.displacement.ravel(), r.damage, 1.0, np.zeros(reference.size), fixed,
                                   values, 1e-10)
    f_s = r.reaction_force_per_depth_history[-1][top, 1].sum()
    f_n = state["force"].reshape(-1, 2)[top, 1].sum()
    assert abs(f_s - f_n) / max(abs(f_s), abs(f_n)) <= 1e-3, (f_s, f_n)
    assert checks[0]["energy_difference"] >= 5e-3, checks
