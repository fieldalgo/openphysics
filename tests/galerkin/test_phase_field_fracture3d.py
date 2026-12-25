# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.phase_field_fracture3d: the CI gates of the 3D phase-field registration (2026-12-23, amendments 1
and 2).

T2 homogeneous bar closed forms (AT1, AT2, with unloading and reloading) and the held, reloaded and reversed
paths of the planar review; T3 the 3D splits (stress and tangent against central differences away from the
kinks, one-sided limits at them, compression, the plane-strain state against the planar engine); T8 the
resolution, size and memory refusals and the warnings; the planar review's checks (rigid motion, a node in no
tetrahedron, tolerances, a prescribed damage below the initial damage, the length-scale warning, separation
under a traction, the seeded long bar); the strength warning. T1, T6 and T9 are in
test_phase_field_fracture3d_planes.py; T4 and T5 are studies/phase_field_fracture3d_gates.py.
"""
import warnings

import numpy as np
import pytest

import galerkin.phase_field_fracture3d as pf3
from galerkin.mesh3d import Mesh3D
from galerkin.phase_field_fracture2d import energy_density as energy_density_2d
from galerkin.phase_field_fracture3d import (SPLITS, PhaseFieldBandLockingWarning, PhaseFieldConvergenceError,
                                             PhaseFieldCrackClosureWarning, PhaseFieldFracture3DResult,
                                             PhaseFieldLoadStepWarning, PhaseFieldResolutionWarning,
                                             PhaseFieldStrengthWarning, _tensor,
                                             energy_density, solve_phase_field_fracture_3d, uniform_strength)
from phase_field3d_meshes import E, GC, NU, bar, rollers

ELL = 1e-3
pytestmark = [pytest.mark.filterwarnings("error::galerkin.phase_field_fracture2d.PhaseFieldResolutionWarning"),
              # bodies smaller than 4 l (the homogeneous bars) warn of the length scale; not what these tests check
              pytest.mark.filterwarnings("ignore:length_scale .* times the body:UserWarning")]
TIGHT = dict(damage_tolerance=1e-12, energy_tolerance=1e-14)


def _solve(mesh, **kw):
    base = dict(youngs_modulus=E, poisson_ratio=NU, critical_energy_release_rate=GC, length_scale=ELL)
    base.update(kw)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PhaseFieldStrengthWarning)
        return solve_phase_field_fracture_3d(mesh, **base)


# ------------------------------------------------------------------------------------------------ T2
def _critical_strain(model):
    return np.sqrt(GC / (3 * E * ELL)) if model == "AT2" else np.sqrt(3 * GC / (8 * E * ELL))


def _homogeneous_damage(model, eps):
    if model == "AT2":
        return E * eps ** 2 * ELL / (E * eps ** 2 * ELL + GC)
    return max(0.0, 1 - 3 * GC / (8 * E * ELL * eps ** 2)) if eps > 0 else 0.0


@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_t2_homogeneous_bar_follows_the_closed_form_with_unloading(model):
    length = ELL / 2
    mesh = bar(length, length / 2, 4, 2)
    ec = _critical_strain(model)
    path = (list(np.linspace(0, 4 * ec, 41)[1:]) + list(np.linspace(4 * ec, 0, 11)[1:])
            + list(np.linspace(0, 4.5 * ec, 21)[1:]))
    r = _solve(mesh, poisson_ratio=0.0, model=model, residual_stiffness=0.0,
               prescribed_displacement=rollers(mesh, length), load_factors=path, **TIGHT)
    assert isinstance(r, PhaseFieldFracture3DResult) and np.allclose(r.load_factor, path)
    envelope = 0.0
    right = mesh.boundary["x1"]
    for k, eps in enumerate(path):
        envelope = max(envelope, _homogeneous_damage(model, eps))
        sigma = (1 - envelope) ** 2 * E * eps
        measured = r.reaction_force_history[k][right, 0].sum() / (length / 2) ** 2
        assert abs(measured - sigma) <= 1e-8 * max(abs(sigma), uniform_strength(E, GC, ELL, "AT2") * 1e-6)
        assert np.abs(r.damage_history[k] - envelope).max() <= 1e-8
        assert np.ptp(r.damage_history[k]) <= 1e-10
        if model == "AT1" and eps < ec * (1 - 1e-12) and k < 40:
            assert np.all(r.damage_history[k] == 0.0)
    peak = max(r.reaction_force_history[k][right, 0].sum() / (length / 2) ** 2 for k in range(40))
    assert peak <= uniform_strength(E, GC, ELL, model) * (1 + 1e-8)
    assert abs(peak / uniform_strength(E, GC, ELL, model) - 1) <= 2e-2


@pytest.mark.parametrize("model", ["AT1", "AT2"])
@pytest.mark.parametrize("path", [[1, 1], [1, 0.5, 1], [1, 0, 1], [1, -1]])
def test_t2_a_held_reloaded_or_reversed_uniform_bar_keeps_its_damage(model, path):
    """Amendment 1, A1: psi+ returns to its earlier maximum; the damage keeps the closed form of the first
    step (uniaxial stress, e = sqrt(Gc / (E l)): AT2 1/2, AT1 5/8) and no step raises."""
    length = 2 * ELL
    mesh = bar(length, ELL, 8, 4)
    u = length * np.sqrt(GC / (E * ELL))
    r = _solve(mesh, model=model, prescribed_displacement=rollers(mesh, u), load_factors=path)
    expected = 0.5 if model == "AT2" else 5 / 8
    for d in r.damage_history:
        assert np.abs(d - expected).max() <= 1e-9
    assert np.all(np.diff(r.damage_history, axis=0) >= 0)


# ------------------------------------------------------------------------------------------------ T3
def _strains(rng, n):
    """Engineering strains of random principal values (every sign pattern), random orientations."""
    lam = rng.uniform(-1, 1, (n, 3)) * 10.0 ** rng.uniform(-6, -3, (n, 1))
    q, _ = np.linalg.qr(rng.normal(size=(n, 3, 3)))
    eps = np.einsum("tij,tj,tkj->tik", q, lam, q)
    return np.column_stack([eps[:, 0, 0], eps[:, 1, 1], eps[:, 2, 2], 2 * eps[:, 1, 2], 2 * eps[:, 0, 2],
                            2 * eps[:, 0, 1]])


def _near_kink(strain, h):
    """True where the central difference step h may cross a kink: an eigenvalue or the trace within ~2 h."""
    lam = np.linalg.eigvalsh(_tensor(strain))
    tr = strain[:, :3].sum(axis=1)
    return (np.abs(lam) <= 4 * h[:, None]).any(axis=1) | (np.abs(tr) <= 6 * h)


@pytest.mark.parametrize("split", ["spectral", "volumetric-deviatoric", "none"])
def test_t3a_stress_and_tangent_are_the_derivatives_away_from_the_kinks(split):
    rng = np.random.default_rng(20261223)
    strain = _strains(rng, 20_000)
    for gap in (1e-4, 1e-8, 1e-12):            # nearly equal eigenvalues
        base = _strains(rng, 2000)
        t = _tensor(base)
        lam, q = np.linalg.eigh(t)
        lam[:, 1] = lam[:, 0] + gap * np.abs(lam).max(axis=1)
        e = np.einsum("tij,tj,tkj->tik", q, lam, q)
        strain = np.vstack([strain, np.column_stack([e[:, 0, 0], e[:, 1, 1], e[:, 2, 2], 2 * e[:, 1, 2],
                                                      2 * e[:, 0, 2], 2 * e[:, 0, 1]])])
    args = dict(youngs_modulus=E, poisson_ratio=NU, split=split)
    psi_p, psi_m, sp_, sm_, cp, cm = energy_density(strain, **args)
    h = 1e-6 * np.abs(strain).max(axis=1)
    keep = ~_near_kink(strain, h)
    assert keep.mean() > 0.8
    scale_s = np.abs(sp_).max() + np.abs(sm_).max()
    scale_c = np.abs(cp).max() + np.abs(cm).max()
    for j in range(6):
        step = np.zeros_like(strain)
        step[:, j] = h
        up = energy_density(strain + step, tangent=False, **args)
        dn = energy_density(strain - step, tangent=False, **args)
        for k, (field, tangent) in enumerate(((psi_p, sp_), (psi_m, sm_))):
            fd = (up[k] - dn[k]) / (2 * h)
            assert np.abs(fd - tangent[:, j])[keep].max() <= 1e-5 * scale_s
        for k, c in ((2, cp), (3, cm)):
            fd = (up[k] - dn[k]) / (2 * h)[:, None]
            assert np.abs(fd - c[:, :, j])[keep].max() <= 1e-5 * scale_c


@pytest.mark.parametrize("split", ["spectral", "volumetric-deviatoric"])
def test_t3a_at_the_kinks_the_tangent_is_symmetric_and_between_the_one_sided_limits(split):
    """Amendment 2, B2: at a sign change of an eigenvalue (or of the trace) and at zero strain there is no
    derivative; the tangent there is symmetric and, entry by entry, between the two one-sided differences."""
    rng = np.random.default_rng(7)
    base = _strains(rng, 3000)
    t = _tensor(base)
    lam, q = np.linalg.eigh(t)
    lam[:, 1] = 0.0                               # an eigenvalue on its kink
    # the one-sided differences have an error of order h / gap: keep the other eigenvalues 1e-3 away from it
    apart = np.minimum(np.abs(lam[:, 0]), np.abs(lam[:, 2])) >= 1e-3 * np.abs(lam).max(axis=1)
    e = np.einsum("tij,tj,tkj->tik", q[apart], lam[apart], q[apart])
    strain = np.column_stack([e[:, 0, 0], e[:, 1, 1], e[:, 2, 2], 2 * e[:, 1, 2], 2 * e[:, 0, 2], 2 * e[:, 0, 1]])
    strain = np.vstack([strain, np.zeros((1, 6))])        # zero strain: d eps+ = I / 2
    args = dict(youngs_modulus=E, poisson_ratio=NU, split=split)
    _, _, _, _, cp, cm = energy_density(strain, **args)
    for c in (cp, cm):
        assert np.abs(c - np.swapaxes(c, 1, 2)).max() <= 1e-9 * np.abs(c).max()
    h = 1e-8 * np.maximum(np.abs(strain).max(axis=1), 1e-6)
    sig0 = energy_density(strain, tangent=False, **args)
    slack = 1e-6 * (np.abs(cp).max() + np.abs(cm).max())
    for j in range(6):
        step = np.zeros_like(strain)
        step[:, j] = h
        up = energy_density(strain + step, tangent=False, **args)
        dn = energy_density(strain - step, tangent=False, **args)
        for k, c in ((2, cp), (3, cm)):
            right = (up[k] - sig0[k]) / h[:, None]
            left = (sig0[k] - dn[k]) / h[:, None]
            lo, hi = np.minimum(left, right), np.maximum(left, right)
            assert np.all(c[:, :, j] >= lo - slack) and np.all(c[:, :, j] <= hi + slack)


def _cube(n=2):
    return bar(ELL / 2, ELL / 2, n, n)


def _all_nodes(mesh, strain):
    """Every node held at u = strain . x: a homogeneous strain state."""
    out = {}
    for i, x in enumerate(mesh.nodes):
        for c in range(3):
            out[(i, c)] = float(strain[c] @ x)
    return out


@pytest.mark.parametrize("split", ["spectral", "volumetric-deviatoric"])
@pytest.mark.parametrize("model", ["AT1", "AT2"])
def test_t3b_equitriaxial_compression_does_not_damage(split, model):
    mesh = _cube()
    ec = _critical_strain(model)
    held = _all_nodes(mesh, -10 * ec * np.eye(3))
    r = _solve(mesh, model=model, split=split, prescribed_displacement=held, load_factors=[0.5, 1.0])
    assert r.damage.max() <= 1e-12


@pytest.mark.parametrize("model", ["AT1", "AT2"])
def test_t3c_uniaxial_strain_compression_spectral_does_not_damage(model):
    mesh = _cube()
    ec = _critical_strain(model)
    strain = np.zeros((3, 3))
    strain[0, 0] = -10 * ec
    r = _solve(mesh, model=model, split="spectral", prescribed_displacement=_all_nodes(mesh, strain),
               load_factors=[0.5, 1.0])
    assert r.damage.max() <= 1e-12


@pytest.mark.parametrize("model", ["AT1", "AT2"])
def test_t3d_no_split_damages_compression_as_tension(model):
    mesh = _cube()
    ec = _critical_strain(model)
    out = []
    for sign in (-1, 1):
        strain = np.zeros((3, 3))
        strain[0, 0] = sign * 3 * ec
        out.append(_solve(mesh, model=model, prescribed_displacement=_all_nodes(mesh, strain),
                          load_factors=[1.0], **TIGHT).damage)
    assert out[1].max() > 0.1 and np.abs(out[0] - out[1]).max() <= 1e-10


@pytest.mark.parametrize("split", ["spectral", "volumetric-deviatoric", "none"])
def test_t3e_the_plane_strain_state_equals_the_planar_engine(split):
    rng = np.random.default_rng(11)
    planar = rng.uniform(-1, 1, (5000, 3)) * 1e-3
    strain = np.column_stack([planar[:, 0], planar[:, 1], np.zeros(5000), np.zeros(5000), np.zeros(5000),
                              planar[:, 2]])
    three = energy_density(strain, youngs_modulus=E, poisson_ratio=NU, split=split, tangent=False)
    two = energy_density_2d(planar, youngs_modulus=E, poisson_ratio=NU, plane="strain", split=split,
                            tangent=False)
    for k in (0, 1):
        assert np.abs(three[k] - two[k]).max() <= 1e-12 * np.abs(two[0]).max()
    for k in (2, 3):
        mine = three[k][:, [0, 1, 5]]
        assert np.abs(mine - two[k]).max() <= 1e-12 * np.abs(two[2]).max()


# ------------------------------------------------------------------------------------------------ T8
def test_t8a_a_mesh_too_coarse_for_the_length_scale_is_refused():
    mesh = bar(4 * ELL, 2 * ELL, 4, 2)                       # longest edge sqrt(3) l
    with pytest.raises(ValueError, match="too coarse for length_scale"):
        _solve(mesh, prescribed_displacement=rollers(mesh, 1e-6), load_factors=[1.0])


def test_t8b_a_crack_grown_into_coarse_tetrahedra_warns():
    mesh = bar(4 * ELL, ELL, 16, 4)                         # longest edge 0.43 l: fine
    nodes = mesh.nodes.copy()
    coarse = nodes[:, 0] > 2 * ELL
    nodes[coarse, 0] = 2 * ELL + (nodes[coarse, 0] - 2 * ELL) * 2.5   # stretched: longest edge about 0.75 l
    stretched = Mesh3D(nodes, mesh.tets, mesh.boundary)
    stretched.tagged_faces = mesh.tagged_faces
    start = np.where(nodes[:, 0] > 5 * ELL, 0.9, 0.0)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = _solve(stretched, initial_damage=start, prescribed_displacement=rollers(stretched, 1e-7),
                   load_factors=[0.5, 1.0])
    assert r.resolution[-1] > 0.5
    # one warning per run, naming both conditions once, with every step and load factor (planar)
    found = [w.message for w in caught if issubclass(w.category, PhaseFieldResolutionWarning)]
    assert len(found) == 1 and found[0].step_indices == [0, 1] and found[0].load_factors == [0.5, 1.0]
    text = str(found[0])
    assert text.count("damaged tetrahedra") == 1 and text.count("driving force") == 1
    assert "where the crack starts and runs" in text


def test_t8d_size_history_and_memory_refusals_come_before_the_solve(monkeypatch):
    mesh = bar(ELL, ELL / 2, 4, 2)
    held = rollers(mesh, 1e-7)

    def fail(*a, **k):
        raise AssertionError("assembled")
    monkeypatch.setattr(pf3, "_Body", fail)
    monkeypatch.setattr(pf3, "MAX_TETS", 10)
    with pytest.raises(ValueError, match="above MAX_TETS"):
        _solve(mesh, prescribed_displacement=held, load_factors=[1.0])
    monkeypatch.setattr(pf3, "MAX_TETS", 600_000)
    monkeypatch.setattr(pf3, "MAX_FREE_DOFS", 10)
    with pytest.raises(ValueError, match="above MAX_FREE_DOFS"):
        _solve(mesh, prescribed_displacement=held, load_factors=[1.0])
    monkeypatch.setattr(pf3, "MAX_FREE_DOFS", 300_000)
    monkeypatch.setattr(pf3, "HISTORY_LIMIT_BYTES", 1000)
    with pytest.raises(ValueError, match="saved histories need"):
        _solve(mesh, prescribed_displacement=held, load_factors=[1.0, 2.0])
    monkeypatch.setattr(pf3, "HISTORY_LIMIT_BYTES", 2 * 1024 ** 3)
    monkeypatch.setattr(pf3, "DIRECT_FORCED_LIMIT", 10)
    with pytest.raises(ValueError, match="'direct' is refused above 10"):
        _solve(mesh, prescribed_displacement=held, load_factors=[1.0], linear_solver="direct")


# ------------------------------------------------------------------ the planar review's checks (amendment 1)
def test_a_body_free_to_move_rigidly_or_a_node_in_no_tetrahedron_is_refused_by_name():
    mesh = _cube()
    one = {(0, 0): 0.0, (0, 1): 0.0, (0, 2): 0.0, ("x1", 0): 1e-7}       # rotation about x is free
    with pytest.raises(ValueError, match="free to move rigidly"):
        _solve(mesh, prescribed_displacement=one, load_factors=[1.0])
    lonely = Mesh3D(np.vstack([mesh.nodes, [[1.0, 1.0, 1.0]]]), mesh.tets, mesh.boundary)
    with pytest.raises(ValueError, match="belong to no tetrahedron"):
        _solve(lonely, prescribed_displacement=rollers(mesh, 1e-7), load_factors=[1.0])


def test_tolerances_bounds_plain_numbers_and_the_damage_that_cannot_decrease():
    mesh = _cube()
    held = rollers(mesh, 1e-7)
    with pytest.raises(ValueError, match="damage_tolerance: a finite number > 0 and at most 1, got 10.0$"):
        _solve(mesh, prescribed_displacement=held, load_factors=[1.0], damage_tolerance=10)
    with pytest.raises(ValueError) as err:
        _solve(mesh, prescribed_displacement=held, load_factors=[1.0], critical_energy_release_rate=np.float64(-1))
    assert "np.float64" not in str(err.value)
    start = np.zeros(len(mesh.nodes))
    start[0] = 0.9
    with pytest.raises(ValueError, match="below its initial_damage 0.9"):
        _solve(mesh, prescribed_displacement=held, load_factors=[1.0], initial_damage=start,
               prescribed_damage={0: 0.2})
    with pytest.raises(TypeError, match="Mesh3D"):
        _solve(object(), prescribed_displacement=held, load_factors=[1.0])


def test_a_length_scale_above_a_quarter_of_the_middle_extent_warns():
    """LENGTH_SCALE_WARNING (0.25, the planar value) of the middle extent: a thin slab 8 l x 5 l x l/4 (the
    smallest extent is a thickness that a crack front runs through) is silent; a cube of l/2 warns."""
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(8 * ELL, 5 * ELL, ELL / 4, 32, 20, 1)
    with warnings.catch_warnings():
        warnings.filterwarnings("error", "length_scale", UserWarning)
        _solve(mesh, prescribed_displacement=rollers(mesh, 1e-9), load_factors=[1.0])
    with pytest.warns(UserWarning, match="0.5 times the body's middle extent"):
        cube = _cube(8)
        _solve(cube, prescribed_displacement=rollers(cube, 1e-9), load_factors=[1.0], length_scale=ELL / 4)


@pytest.mark.parametrize("model", ["AT1", "AT2"])
def test_a_traction_past_the_peak_stops_with_the_separation_named(model):
    mesh = bar(2 * ELL, ELL, 8, 4)
    held = {("x0", 0): 0.0, ("y0", 1): 0.0, ("z0", 2): 0.0}
    below = _solve(mesh, model=model, prescribed_displacement=held, traction={"x1": (1e8, 0.0, 0.0)},
                   load_factors=[0.5, 1.0])
    assert np.abs(below.displacement).max() <= 1e-3 * 2 * ELL
    with pytest.raises(PhaseFieldConvergenceError, match="separated under the traction") as err:
        _solve(mesh, model=model, prescribed_displacement=held, traction={"x1": (2e9, 0.0, 0.0)},
               load_factors=[0.05, 1.0])
    assert err.value.step_index == 1 and err.value.load_factor == 0.05
    assert err.value.displacement.shape == (len(mesh.nodes), 3)


@pytest.mark.slow
def test_a_long_uniform_bar_stays_uniform_without_a_seed_and_breaks_with_one():
    """Amendment 1, A2: alternate minimisation stops at a stationary point; without a seed a long bar pulled
    past its peak stays uniform; initial_damage 0.5 on the mid-section localises one crack that breaks it."""
    mesh = bar(10 * ELL, 0.75 * ELL, 40, 3)
    e_c = np.sqrt(GC / (E * ELL))
    out = {}
    for seed in (False, True):
        start = np.where(np.isclose(mesh.nodes[:, 0], 5 * ELL), 0.5, 0.0) if seed else None
        r = _solve(mesh, model="AT2", initial_damage=start, load_factors=list(np.linspace(0.1, 1, 10)),
                   prescribed_displacement=rollers(mesh, 10 * ELL * 2 * e_c))
        force = np.array([h[mesh.boundary["x1"], 0].sum() for h in r.reaction_force_history])
        out[seed] = (abs(force[-1]) / np.abs(force).max(), r.damage, r.strain_energy[-1] + r.fracture_energy[-1])
    ratio, damage, energy = out[False]
    assert np.ptp(damage) <= 1e-6 and ratio >= 0.2
    seeded_ratio, seeded_damage, seeded_energy = out[True]
    assert seeded_ratio <= 1e-2 and seeded_damage.max() >= 0.99 and seeded_energy < 0.5 * energy


# ------------------------------------------------------------------ the strength warning (amendment 2)
def test_the_uniform_strength_is_reported_and_a_load_near_it_warns():
    mesh = bar(2 * ELL, ELL, 8, 4)
    strength = uniform_strength(E, GC, ELL, "AT1")
    assert strength == pytest.approx(np.sqrt(3 * E * GC / (8 * ELL)))
    held = {("x0", 0): 0.0, ("y0", 1): 0.0, ("z0", 2): 0.0}
    with warnings.catch_warnings():
        warnings.simplefilter("error", PhaseFieldStrengthWarning)
        r = solve_phase_field_fracture_3d(mesh, youngs_modulus=E, poisson_ratio=NU, critical_energy_release_rate=GC,
                                          length_scale=ELL, model="AT1", prescribed_displacement=held,
                                          traction={"x1": (0.5 * strength, 0.0, 0.0)}, load_factors=[1.0])
    assert r.uniform_strength == strength
    with pytest.warns(PhaseFieldStrengthWarning, match="strength may govern"):
        solve_phase_field_fracture_3d(mesh, youngs_modulus=E, poisson_ratio=NU, critical_energy_release_rate=GC,
                                      length_scale=ELL, model="AT1", prescribed_displacement=held,
                                      traction={"x1": (0.85 * strength, 0.0, 0.0)}, load_factors=[1.0])



@pytest.mark.parametrize("model", ["AT1", "AT2"])
def test_a_uniform_bar_loaded_past_its_peak_warns_in_both_models(model):
    """AT2 damages from zero load: an element below d = 0.01 carries at most 0.30 of the strength, so the warning
    judges the tetrahedra below the damage at the peak (STRENGTH_DAMAGE, 1/4 for AT2)."""
    length = ELL / 2
    mesh = bar(length, length / 2, 4, 2)
    ec = _critical_strain(model)
    with pytest.warns(PhaseFieldStrengthWarning, match="strength may govern"):
        solve_phase_field_fracture_3d(mesh, youngs_modulus=E, poisson_ratio=0.0, critical_energy_release_rate=GC,
                                      length_scale=ELL, model=model, residual_stiffness=0.0,
                                      prescribed_displacement=rollers(mesh, length),
                                      load_factors=list(np.linspace(0, 1.5 * ec, 16)[1:]))


def test_a_poisson_ratio_near_one_half_warns_of_locking():
    mesh = bar(2 * ELL, ELL, 8, 4)
    held = rollers(mesh, 1e-7)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        warnings.filterwarnings("ignore", "length_scale", UserWarning)
        _solve(mesh, poisson_ratio=0.49, prescribed_displacement=held, load_factors=[1.0])
    with pytest.warns(UserWarning, match="lock as nu approaches 1/2"):
        _solve(mesh, poisson_ratio=0.495, prescribed_displacement=held, load_factors=[1.0])


# ------------------------------------------------------------------ the planar re-review: hysteresis and separation
@pytest.mark.parametrize("model", ["AT1", "AT2"])
@pytest.mark.parametrize("damage_tolerance", [1e-10, pytest.param(1e-8, marks=pytest.mark.slow)])
@pytest.mark.parametrize("path", [[1, 0.5, 1], [1, 0, -1], [0.5, 1, 1]])
def test_a_plate_held_in_y_and_z_on_both_sides_follows_reloaded_and_reversed_paths(model, damage_tolerance, path):
    """The 3D analogue of the planar plate held on both sides: damage concentrates near the held edges, where
    bound nodes carry multipliers below the active-set band; with the hysteresis band every path converges and
    the damage never decreases."""
    mesh = bar(4 * ELL, 0.75 * ELL, 16, 3)
    u = 0.8 * 4 * ELL * np.sqrt(GC / (E * ELL))          # 0.55 (the planar case) leaves AT1 elastic here
    held = {("x0", 0): 0.0, ("x0", 1): 0.0, ("x0", 2): 0.0, ("x1", 1): 0.0, ("x1", 2): 0.0, ("x1", 0): u}
    r = _solve(mesh, model=model, damage_tolerance=damage_tolerance, load_factors=path, prescribed_displacement=held)
    assert np.all(np.diff(r.damage_history, axis=0) >= 0)
    assert r.damage.max() > 0


def _through_cracked_block():
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(4 * ELL, 4 * ELL, ELL, 16, 16, 4)
    ys = np.unique(mesh.nodes[:, 1])
    rows = np.isclose(mesh.nodes[:, 1], ys[8]) | np.isclose(mesh.nodes[:, 1], ys[9])
    return mesh, {int(i): 1.0 for i in np.flatnonzero(rows)}, 4 * ELL


@pytest.mark.parametrize("traction", [1e5, 1e6])
def test_a_small_traction_on_a_through_crack_stops_with_the_separation_named(traction):
    mesh, crack, size = _through_cracked_block()
    held = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0}
    with pytest.raises(PhaseFieldConvergenceError, match="separated under the traction"):
        _solve(mesh, prescribed_displacement=held, prescribed_damage=crack, traction={"y1": (0.0, traction, 0.0)},
               load_factors=[1.0])


@pytest.mark.slow
def test_large_prescribed_and_rigid_motions_are_not_a_separation():
    """Without a traction nothing is checked: a through crack opened by a prescribed displacement of 1.2 times the
    block, and a bar moved rigidly by 1.08 times its length, converge."""
    mesh, crack, size = _through_cracked_block()
    held = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0, ("y1", 0): 0.0, ("y1", 2): 0.0, ("y1", 1): 1.2 * size}
    r = _solve(mesh, prescribed_displacement=held, prescribed_damage=crack, load_factors=[1.0])
    assert np.abs(r.displacement[:, 1]).max() == pytest.approx(1.2 * size)
    b = bar(4 * ELL, ELL, 16, 4)
    shift = 1.08 * 4 * ELL
    moved = _solve(b, load_factors=[1.0], prescribed_displacement={("x0", 0): shift, ("x0", 1): 0.0, ("x0", 2): 0.0,
                                                                   ("x1", 0): shift})
    assert np.allclose(moved.displacement[:, 0], shift, rtol=1e-12) and moved.damage.max() == 0


@pytest.mark.parametrize("split", ["volumetric-deviatoric", pytest.param("spectral", marks=pytest.mark.slow)])
def test_a_closed_through_crack_in_compression_carries_the_traction(split):
    """A laterally confined block with a through crack, compressed by a traction: the closed crack carries the
    load (the reaction equals it) and the residual stiffness carries almost none of the energy: no separation."""
    mesh, crack, size = _through_cracked_block()
    held = {("y0", 1): 0.0, ("x0", 0): 0.0, ("x1", 0): 0.0, ("z0", 2): 0.0, ("z1", 2): 0.0}
    r = _solve(mesh, split=split, prescribed_displacement=held, prescribed_damage=crack,
               traction={"y1": (0.0, -7.53e7, 0.0)}, load_factors=[1.0])
    reaction = r.reaction_force_history[-1][mesh.boundary["y0"], 1].sum()
    assert reaction == pytest.approx(7.53e7 * size * ELL, rel=1e-9)


@pytest.mark.parametrize("traction", [1e5, 1e6])
def test_a_crack_mouth_on_the_loaded_face_is_not_a_separation(traction):
    """An edge crack whose mouth nodes lie on the face that carries a small traction: the body is intact around
    the crack, so the step converges."""
    mesh, _, size = _through_cracked_block()
    ys = np.unique(mesh.nodes[:, 1])
    rows = np.isclose(mesh.nodes[:, 1], ys[8]) | np.isclose(mesh.nodes[:, 1], ys[9])
    mouth = {int(i): 1.0 for i in np.flatnonzero(rows & (mesh.nodes[:, 0] <= 0.3 * size + 1e-12))}
    held = {("x1", 0): 0.0, ("x1", 1): 0.0, ("x1", 2): 0.0}
    r = _solve(mesh, prescribed_damage=mouth, traction={"x0": (-traction, 0.0, 0.0)},
               prescribed_displacement=held, load_factors=[1.0])
    assert r.damage.max() == 1.0 and np.abs(r.displacement).max() < 1e-3 * size


# ------------------------------------------------------------------ the planar review of the 3D findings
def _notched_slab(coarse):
    """A slab 6 l x 2 l x l/4 with a notch (d = 1 held on the node layer y = l for x <= 3 l), cells of l/4 except
    two cells of `coarse` on either side of the notch tip in x."""
    from galerkin.mesh3d import box_mesh
    fine = ELL / 4
    left = np.arange(0.0, 3 * ELL - coarse - 1e-12 * ELL, fine)
    xs = np.concatenate([left, [3 * ELL - coarse, 3 * ELL, 3 * ELL + coarse],
                         np.arange(3 * ELL + coarse + fine, 6 * ELL + 1e-12 * ELL, fine)])
    xs = np.unique(np.round(xs / (1e-9 * ELL)) * (1e-9 * ELL))
    base = box_mesh(1.0, 2 * ELL, fine, len(xs) - 1, 8, 1)
    nodes = base.nodes.copy()
    nodes[:, 0] = xs[np.rint(nodes[:, 0] * (len(xs) - 1)).astype(int)]
    mesh = Mesh3D(nodes, base.tets, base.boundary)
    mesh.tagged_faces = base.tagged_faces
    notch = np.flatnonzero(np.isclose(nodes[:, 1], ELL) & (nodes[:, 0] <= 3 * ELL + 1e-9 * ELL))
    return mesh, {int(i): 1.0 for i in notch}


@pytest.mark.parametrize("coarse,warns", [(2.0, True), (1.0, True), (0.25, False)])
def test_a_coarse_crack_tip_warns_before_any_damage(coarse, warns):
    """DRIVING_SHARE (the planar rule): after a step, a tetrahedron whose driving force (1 - d) psi+ is at least
    half the largest and that is longer than l/2 warns, before any damage reaches 0.5 there."""
    mesh, notch = _notched_slab(coarse * ELL)
    held = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0, ("y1", 1): 1e-8}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _solve(mesh, model="AT1", prescribed_damage=notch, prescribed_displacement=held, load_factors=[1.0])
    tip = [w for w in caught if issubclass(w.category, PhaseFieldResolutionWarning)
           and "largest damage driving force" in str(w.message)]
    assert bool(tip) == warns


def _cut_block():
    """The through-cracked block: the part above the crack is held only through broken nodes."""
    mesh, crack, size = _through_cracked_block()
    upper = np.flatnonzero(mesh.nodes[:, 1] > np.unique(mesh.nodes[:, 1])[9] + 1e-9 * ELL)
    lower = np.flatnonzero((mesh.nodes[:, 1] < np.unique(mesh.nodes[:, 1])[8] - 1e-9 * ELL)
                           & (mesh.nodes[:, 1] > 1e-9 * ELL))                 # above y0, below the crack
    return mesh, crack, size, upper, lower


def test_a_loose_piece_under_a_traction_beside_a_larger_prescribed_load_stops():
    """The whole-body share stays small when a prescribed load stores more energy elsewhere; the piece cut off by
    broken nodes and loaded by the traction is checked by itself and stops."""
    mesh, crack, size, upper, lower = _cut_block()
    held = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0}
    right = np.flatnonzero(np.isclose(mesh.nodes[:, 0], size))
    held.update({(int(i), 0): 1e-3 * size for i in np.intersect1d(right, lower)})
    with pytest.raises(PhaseFieldConvergenceError, match="a piece of .* separated under the traction"):
        _solve(mesh, prescribed_displacement=held, prescribed_damage=crack, traction={"y1": (0.0, 1e5, 0.0)},
               load_factors=[1.0])


def test_a_singular_displacement_matrix_names_the_residual_stiffness():
    """Three broken node layers and residual_stiffness 0: the middle layer's nodes touch only tetrahedra with no
    stiffness, so the factor is exactly singular; SuperLU's RuntimeError becomes PhaseFieldConvergenceError."""
    mesh, crack, size = _through_cracked_block()
    ys = np.unique(mesh.nodes[:, 1])
    band = {int(i): 1.0 for i in np.flatnonzero(np.isclose(mesh.nodes[:, 1], ys[10]))}
    held = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0, ("y1", 0): 0.0, ("y1", 1): 1e-6 * size, ("y1", 2): 0.0}
    with pytest.raises(PhaseFieldConvergenceError, match="singular.*residual_stiffness 0") as err:
        _solve(mesh, prescribed_displacement=held, prescribed_damage={**crack, **band}, residual_stiffness=0.0,
               linear_solver="direct", load_factors=[0.5, 1.0])
    assert err.value.step_index == 0


def test_the_private_staggered_hook_saves_and_resumes_an_iterate(monkeypatch):
    """The study hook (not API): resuming a step from an iterate saved after iteration 1 ends where the plain run
    ends, and the hook sees every iteration."""
    import galerkin.phase_field_fracture3d as pf3
    mesh = bar(2 * ELL, ELL, 8, 4)
    held = {("x0", 0): 0.0, ("y0", 1): 0.0, ("z0", 2): 0.0, ("x1", 0): 2 * ELL * np.sqrt(GC / (E * ELL))}
    kw = dict(prescribed_displacement=held, load_factors=[1.0], damage_tolerance=1e-10)
    plain = _solve(mesh, **kw)

    class Saver:
        seen, saved = [], None

        def start(self, step):
            return None

        def iteration(self, step, it, u, d):
            self.seen.append(it)
            if it == 1:
                Saver.saved = (it, u.copy(), d.copy())

    monkeypatch.setattr(pf3, "_staggered_hook", Saver())
    _solve(mesh, **kw)
    assert plain.staggered_iterations[-1] >= 2 and Saver.saved is not None
    assert Saver.seen == list(range(1, int(plain.staggered_iterations[-1]) + 1))

    class Resumer(Saver):
        def start(self, step):
            return Saver.saved

    monkeypatch.setattr(pf3, "_staggered_hook", Resumer())
    resumed = _solve(mesh, **kw)
    assert resumed.staggered_iterations[-1] == plain.staggered_iterations[-1]
    assert np.abs(resumed.damage - plain.damage).max() <= 1e-12


def _seeded_bar(width, depth, cells_w, cells_d):
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(width, depth, 4 * ELL, cells_w, cells_d, 16)
    start = np.where(np.isclose(mesh.nodes[:, 2], 2 * ELL, atol=1e-9 * ELL), 0.5, 0.0)
    ec = np.sqrt(3 * GC / (8 * E * ELL))
    held = {("z0", 0): 0.0, ("z0", 1): 0.0, ("z0", 2): 0.0, ("z1", 0): 0.0, ("z1", 1): 0.0, ("z1", 2): 12 * ec * ELL}
    return mesh, dict(model="AT1", initial_damage=start, prescribed_displacement=held)


def _load_step_warnings(mesh, kw, factors):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _solve(mesh, load_factors=factors, **kw)
    return [w.message for w in caught if issubclass(w.category, PhaseFieldLoadStepWarning)]


def test_a_crack_grown_in_one_large_step_warns_with_its_step(monkeypatch):
    """PhaseFieldLoadStepWarning: the crack area grown in a step (fracture-energy increase over Gc, from the damage
    relaxed at zero load) above (JUMP_LENGTH l)^2 while the load rises by more than 10 %. A seeded bar of section
    2 l x l/2 broken in one step warns with JUMP_LENGTH lowered to 0.5 (its section is l^2); loaded below the
    break it does not (its unstable break jumps in any step). The full-size case is the slow test below."""
    import galerkin.phase_field_fracture3d as pf3
    monkeypatch.setattr(pf3, "JUMP_LENGTH", 0.5)
    mesh, kw = _seeded_bar(2 * ELL, ELL / 2, 8, 2)
    one = _load_step_warnings(mesh, kw, [1.0])
    assert len(one) == 1 and one[0].step_indices == [0] and one[0].load_factors == [1.0]
    assert not _load_step_warnings(mesh, kw, [0.1, 0.2])


@pytest.mark.slow
def test_a_section_of_six_square_lengths_broken_in_one_step_warns():
    """With the registered JUMP_LENGTH 2: a section 3 l x 2 l broken in one step grows about 4.4 l^2 > (2 l)^2."""
    mesh, kw = _seeded_bar(3 * ELL, 2 * ELL, 12, 8)
    one = _load_step_warnings(mesh, kw, [1.0])
    assert len(one) == 1 and one[0].step_indices == [0]


def test_a_loose_piece_on_a_symmetry_plane_is_not_held_by_one_component():
    """The piece above the crack, held only by uz = 0 on its face z = 0 (a symmetry plane), can still slide along x:
    held in one component it is not held, so a traction along x stops the step, even with a prescribed load that
    stores more energy below the crack (planar G2)."""
    mesh, crack, size, upper, lower = _cut_block()
    held = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0}
    held.update({(int(i), 2): 0.0 for i in upper if np.isclose(mesh.nodes[i, 2], 0.0)})
    right = np.flatnonzero(np.isclose(mesh.nodes[:, 0], size))
    held.update({(int(i), 0): 1e-3 * size for i in np.intersect1d(right, lower)})   # more energy elsewhere
    with pytest.raises(PhaseFieldConvergenceError, match="a piece of .* separated under the traction"):
        _solve(mesh, prescribed_displacement=held, prescribed_damage=crack, traction={"y1": (1e5, 0.0, 0.0)},
               load_factors=[1.0])


def test_with_no_residual_stiffness_a_cut_off_piece_is_named_when_newton_fails():
    """residual_stiffness 0: the piece cut off by three broken layers has no equilibrium under the traction, the
    displacement solve fails, and the error names the piece instead of the Newton iterations (planar G3)."""
    mesh, crack, size = _through_cracked_block()
    ys = np.unique(mesh.nodes[:, 1])
    band = {int(i): 1.0 for i in np.flatnonzero(np.isclose(mesh.nodes[:, 1], ys[10]))}
    held = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0}
    with pytest.raises(PhaseFieldConvergenceError, match="a piece of .*residual_stiffness 0 leaves nothing"):
        _solve(mesh, prescribed_displacement=held, prescribed_damage={**crack, **band}, residual_stiffness=0.0,
               traction={"y1": (0.0, 1e5, 0.0)}, linear_solver="direct", load_factors=[1.0])


# ------------------------------------------------------------------ the second planar review: R1, R2, K1
def test_a_cut_off_piece_on_rollers_loaded_across_them_converges():
    """R1: the piece above a through crack, on rollers at its top (uy = 0) and pressed across them by a traction
    there, is in equilibrium through the rollers: the traction does no work on the motions they leave free."""
    mesh, crack, size, upper, lower = _cut_block()
    held = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0, ("y1", 1): 0.0}
    r = _solve(mesh, prescribed_displacement=held, prescribed_damage=crack, traction={"y1": (0.0, -1e5, 0.0)},
               load_factors=[1.0])
    assert np.abs(r.displacement).max() < 1e-3 * size


@pytest.mark.slow
def test_with_no_residual_stiffness_a_crack_pressed_shut_converges_with_the_spectral_split():
    """R1: with k = 0 a cut-off piece is judged by the share of k = 1e-6; a through crack pressed shut by a
    traction carries the load in compression (spectral), so the step converges and the reaction equals it."""
    mesh, crack, size = _through_cracked_block()
    held = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0, ("x0", 0): 0.0, ("z0", 2): 0.0}
    r = _solve(mesh, split="spectral", residual_stiffness=0.0, prescribed_displacement=held, prescribed_damage=crack,
               traction={"y1": (0.0, -1e6, 0.0)}, load_factors=[1.0])
    reaction = r.reaction_force_history[-1][mesh.boundary["y0"], 1].sum()
    assert reaction == pytest.approx(1e6 * size * ELL, rel=1e-6)


def test_uniform_at2_damage_before_the_peak_is_not_crack_growth(monkeypatch):
    """R2: the crack area is the volume with mean d >= 0.5 over the band width, so the diffuse AT2 damage of a
    homogeneous bar before its peak (d about 0.23 at 0.95 e_c) grows none, even with the threshold lowered to
    (0.01 l)^2; past the peak (2 e_c, d 0.57) the whole bar counts."""
    import galerkin.phase_field_fracture3d as pf3
    monkeypatch.setattr(pf3, "JUMP_LENGTH", 0.01)
    length = ELL / 2
    mesh = bar(length, length / 2, 4, 2)
    ec = _critical_strain("AT2")
    kw = dict(model="AT2", poisson_ratio=0.0, residual_stiffness=0.0, prescribed_displacement=rollers(mesh, length))
    assert not _load_step_warnings(mesh, kw, [0.95 * ec])
    assert len(_load_step_warnings(mesh, kw, [2.0 * ec])) == 1


def _pressed_block():
    """A block 1 x 1 x 0.3 mm with an edge crack of 0.3 mm (two broken node layers), pressed 100 nm at its top; cells
    of 0.1 mm and l = 0.4 mm for speed (the page's numbers are on cells of 0.05 mm, l = 0.2 mm)."""
    from galerkin.mesh3d import box_mesh
    mm = 1e-3
    mesh = box_mesh(1 * mm, 1 * mm, 0.3 * mm, 10, 10, 3)
    p = mesh.nodes
    rows = np.isclose(p[:, 1], 0.5 * mm) | np.isclose(p[:, 1], 0.6 * mm)
    crack = {int(i): 1.0 for i in np.flatnonzero(rows & (p[:, 0] <= 0.3 * mm + 1e-9 * mm))}
    through = {int(i): 1.0 for i in np.flatnonzero(rows)}
    return mesh, crack, through, dict(length_scale=0.4 * mm, model="AT1")


def _closure_warnings(mesh, factors, **kw):
    """The run, its closing-crack warnings and its band-locking warnings."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = _solve(mesh, load_factors=factors, **kw)
    return (r, [w.message for w in caught if issubclass(w.category, PhaseFieldCrackClosureWarning)],
            [w.message for w in caught if issubclass(w.category, PhaseFieldBandLockingWarning)])


@pytest.mark.parametrize("split,closing,locking", [("none", True, False), ("volumetric-deviatoric", True, False),
                                                   ("spectral", False, True)])
def test_a_closing_crack_warns_with_the_splits_that_lose_its_contact(split, closing, locking):
    """B1 (the planar rule on the tetrahedra): the pressed edge crack warns closing with "none" (lost contact 2.36 of
    the strain energy near the crack, 0.50 of the intact reaction) and "volumetric-deviatoric" (0.0134, 0.53), not
    with "spectral" (0.92). On this coarse block (l = 0.4 mm, above a quarter of the body) spectral also warns that the
    band locks (0.024 of the energy near the crack): a false alarm, as its reaction is below the intact one; on the
    page's mesh (cells of 0.05 mm, l = 0.2 mm) it is silent (registered, not met)."""
    mesh, crack, _, base = _pressed_block()
    press = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0, ("y1", 1): -100e-9}
    _, found, locks = _closure_warnings(mesh, [1.0], split=split, prescribed_displacement=press,
                                        prescribed_damage=crack, **base)
    assert bool(found) == closing and bool(locks) == locking
    if closing:
        assert found[0].step_indices == [0] and "pressed shut" in str(found[0]) and "split='spectral'" in str(found[0])
        assert "5 to 27 % too stiff" in str(found[0]) and "only a bound" in str(found[0])


def _open_slab():
    """B4: a slab 1 x 2 x 0.1 mm on cells of 0.1 mm (1,200 tetrahedra), an edge crack of 0.3 mm held on three node
    layers across y = 1 mm, the bottom clamped, both faces held in z and the top raised 20 nm; AT2, l = 0.36 mm."""
    from galerkin.mesh3d import box_mesh
    mm = 1e-3
    mesh = box_mesh(1 * mm, 2 * mm, 0.1 * mm, 10, 20, 1)
    p = mesh.nodes
    band = (np.abs(p[:, 1] - 1 * mm) <= 0.1 * mm + 1e-12) & (p[:, 0] <= 0.3 * mm + 1e-12)
    pull = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0, ("z0", 2): 0.0, ("z1", 2): 0.0, ("y1", 1): 20e-9}
    return mesh, dict(length_scale=0.36 * mm, model="AT2", prescribed_displacement=pull,
                      prescribed_damage={int(i): 1.0 for i in np.flatnonzero(band)})


@pytest.mark.parametrize("split,warns", [("spectral", True), ("volumetric-deviatoric", False)])
def test_b4_an_open_edge_crack_with_the_spectral_split_warns_that_it_is_too_stiff(split, warns):
    """B4 (the planar amendment-4 rule on the tetrahedra): no crack is closed, so the response is compared with one
    more displacement solve with the same damage and split "none". Spectral differs by 13.2 % and warns
    PhaseFieldBandLockingWarning; volumetric-deviatoric keeps nothing across the open band and is silent."""
    mesh, base = _open_slab()
    _, found, locks = _closure_warnings(mesh, [1.0], split=split, **base)
    assert not found and bool(locks) == warns, [str(w) for w in locks]
    if warns:
        assert "the crack is open" in str(locks[0]) and "differs by 13.2" in str(locks[0]), str(locks[0])
        assert locks[0].step_indices == [0]


@pytest.mark.slow
def test_a_crack_broken_through_and_unloaded_does_not_warn_of_closure():
    """A block broken through, pulled 100 nm and unloaded: no split warns of closure (the unloaded step has no energy
    to judge, CLOSURE_FLOOR) and none warns that the band locks. Under the node-reaction norm spectral warned at the
    pulled step, a false alarm; the energy measure of amendment 4b gives D = 3.5e-4 there (N1)."""
    mesh, _, through, base = _pressed_block()
    pull = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0, ("y1", 0): 0.0, ("y1", 1): 100e-9, ("y1", 2): 0.0}
    for split in SPLITS:
        _, found, locks = _closure_warnings(mesh, [1.0, 0.0], split=split, prescribed_displacement=pull,
                                            prescribed_damage=through, **base)
        assert not found, split
        assert not locks, split


def _open_checks():
    """The open-crack comparisons of the last solve: D >= -1e-9 wherever it was made (the split's energy at a given
    damage is never below that of split "none" in exact arithmetic)."""
    checks = list(pf3._OPEN_CRACK_CHECKS)
    for c in checks:
        assert c["energy_difference"] is None or c["energy_difference"] >= -1e-9, c
    return checks


@pytest.mark.parametrize("split", ["spectral", "volumetric-deviatoric"])
def test_n1_a_through_crack_pulled_open_is_silent_with_both_splits(split):
    """Amendment 4b, N1: the through crack of the block pulled open 100 nm, nothing closed (contact share 0). The
    energy at the given loads differs from split "none" by D = 3.5e-4 (spectral) and 6.6e-7 (volumetric-deviatoric):
    both silent (the node-reaction norm made spectral warn, a false alarm)."""
    mesh, _, through, base = _pressed_block()
    pull = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0, ("y1", 0): 0.0, ("y1", 1): 100e-9, ("y1", 2): 0.0}
    _, found, locks = _closure_warnings(mesh, [1.0], split=split, prescribed_displacement=pull,
                                        prescribed_damage=through, **base)
    checks = _open_checks()
    assert not found and not locks, [str(w) for w in locks]
    assert len(checks) == 1 and checks[0]["contact"] < 0.01 and checks[0]["energy_difference"] < 1e-3, checks


def _cracked_box(crack):
    """N2, N4, N5: a box 1 x 1 x 1 mm on 10 x 10 x 11 cells, AT2, l = 0.36 mm, k = 1e-6, the bottom held. crack:
    "flat" (node layers 5 and 6 where x <= 0.5 mm), "skew" (layers k and k + 1 with k = 4 + round(2 y / 1 mm), a
    staircase rising two layers, 0.18 mm, across y: about 10 degrees, where x <= 0.5 mm) or "through" (layers 5
    and 6, every x)."""
    from galerkin.mesh3d import box_mesh
    mm = 1e-3
    mesh = box_mesh(1 * mm, 1 * mm, 1 * mm, 10, 10, 11)
    p = mesh.nodes
    layer = np.rint(p[:, 2] / (mm / 11)).astype(int)
    k = 4 + np.rint(2 * p[:, 1] / mm).astype(int) if crack == "skew" else np.full(len(p), 5)
    band = (layer == k) | (layer == k + 1)
    if crack != "through":
        band &= p[:, 0] <= 0.5 * mm + 1e-12
    return mesh, dict(length_scale=0.36 * mm, model="AT2", residual_stiffness=1e-6,
                      prescribed_damage={int(i): 1.0 for i in np.flatnonzero(band)})


@pytest.mark.parametrize("crack", ["flat", pytest.param("skew", marks=pytest.mark.slow)])
@pytest.mark.parametrize("split,warns", [("spectral", True), ("volumetric-deviatoric", False)])
def test_n2_an_edge_crack_pulled_open_warns_with_spectral_only(crack, split, warns):
    """Amendment 4b, N2: the edge crack of the box, the top moved 100 nm along z (every component prescribed).
    Spectral is stiffer than split "none" by D = 9.2 % (flat) and 9.9 % (skew) and warns; volumetric-deviatoric by
    1.8e-4 and 1.6e-4, silent."""
    mesh, base = _cracked_box(crack)
    pull = {("z0", 0): 0.0, ("z0", 1): 0.0, ("z0", 2): 0.0, ("z1", 0): 0.0, ("z1", 1): 0.0, ("z1", 2): 100e-9}
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "length_scale .* times the body", UserWarning)
        _, found, locks = _closure_warnings(mesh, [1.0], split=split, prescribed_displacement=pull, **base)
    checks = _open_checks()
    assert not found and len(checks) == 1 and checks[0]["contact"] < 0.01, checks
    assert (checks[0]["energy_difference"] > 0.05) == warns, checks
    assert bool(locks) == warns, [str(w) for w in locks]
    if warns:
        assert "the crack is open" in str(locks[0]) and "energy at the given loads" in str(locks[0]), str(locks[0])


def _turned(mesh, mean, turn):
    """The top of the box moved along z by 100 nm (mean + turn (2 x / 1 mm - 1)), x and y held: turned about the line
    x = 0.5 mm of the crack plane."""
    p = mesh.nodes
    pd = {("z0", 0): 0.0, ("z0", 1): 0.0, ("z0", 2): 0.0}
    for i in mesh.boundary["z1"]:
        pd[(int(i), 0)] = pd[(int(i), 1)] = 0.0
        pd[(int(i), 2)] = 100e-9 * (mean + turn * (2 * p[i, 0] / 1e-3 - 1))
    return pd


@pytest.mark.slow
@pytest.mark.parametrize("turn,spectral_warns", [(0.5, True), (0.0, False)])
@pytest.mark.parametrize("split", ["spectral", "volumetric-deviatoric"])
def test_n4_n5_a_through_crack_open_everywhere_warns_with_spectral_only_when_turned(turn, spectral_warns, split):
    """Amendment 4b, N4 (turn 0.5: the opening 50 to 150 nm across x) and N5 (turn 0: 100 nm), two steps. No node is
    in contact at either step (contact share 0). N4: spectral D = 0.996 at both steps, warns (its band also locks);
    volumetric-deviatoric 2.5e-8, silent. N5: 8.6e-5 and 1.3e-8, both silent."""
    mesh, base = _cracked_box("through")
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "length_scale .* times the body", UserWarning)
        _, found, locks = _closure_warnings(mesh, [0.5, 1.0], split=split,
                                            prescribed_displacement=_turned(mesh, 1.0, turn), **base)
    checks = _open_checks()
    warns = spectral_warns and split == "spectral"
    assert not found and len(checks) == 2 and all(c["contact"] < 0.01 for c in checks), checks
    assert all((c["energy_difference"] > 0.05) == warns for c in checks), checks
    open_crack = [w for w in locks if "the crack is open" in str(w)]
    assert bool(open_crack) == warns, [str(w) for w in locks]


def test_a_sheared_and_slightly_pressed_through_crack_locks_with_spectral():
    """B3 (the planar rule on the tetrahedra): a through crack sheared 100 nm and pressed 1 nm. Spectral keeps the
    shear across its band, carries 11.6 times the intact normal force and warns PhaseFieldBandLockingWarning, not
    closing; "none" loses the contact (1e-5 of the intact force) and warns PhaseFieldCrackClosureWarning, not
    locking."""
    mesh, _, through, base = _pressed_block()
    top = mesh.boundary["y1"]
    held = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0, ("y1", 0): 100e-9, ("y1", 1): -1e-9, ("y1", 2): 0.0}
    intact = _solve(mesh, prescribed_displacement=held, load_factors=[1.0], **base)
    normal = intact.reaction_force_history[-1][top, 1].sum()
    r, found, locks = _closure_warnings(mesh, [1.0], split="spectral", prescribed_displacement=held,
                                        prescribed_damage=through, **base)
    assert locks and not found
    # the locking share and the B4 comparison with split "none" both note step 0
    assert "no split of this engine releases a sliding crack" in str(locks[0]) and locks[0].step_indices == [0, 0]
    assert "the crack is open" in str(locks[0])
    assert r.reaction_force_history[-1][top, 1].sum() / normal > 5
    r, found, locks = _closure_warnings(mesh, [1.0], split="none", prescribed_displacement=held,
                                        prescribed_damage=through, **base)
    assert found and not locks
    assert abs(r.reaction_force_history[-1][top, 1].sum() / normal) < 1e-3


# ------------------------------------------------------------------ the third review: T1, T2, T3
def test_an_end_piece_on_two_symmetry_planes_loaded_along_one_of_them_converges():
    """T1: a bar 8 l x l x l cut at x = 5 l to 5.25 l (two broken layers), the near half pulled 2 um at x = 0; the
    end piece rests on the symmetry planes y = 0 (uy = 0) and z = 0 (uz = 0) and a traction along y presses it onto
    the first: it does no work on the one motion they leave free (along x), so the piece is held."""
    mesh = bar(8 * ELL, ELL, 32, 4)
    x = mesh.nodes[:, 0]
    cut = {int(i): 1.0 for i in np.flatnonzero(np.isclose(x, 5 * ELL) | np.isclose(x, 5.25 * ELL))}
    held = {("y0", 1): 0.0, ("z0", 2): 0.0, ("x0", 0): -2e-6}
    for pressure in (1e5, 1e6):
        r = _solve(mesh, prescribed_displacement=held, prescribed_damage=cut,
                   traction={"y1": (0.0, -pressure, 0.0)}, load_factors=[1.0])
        assert np.abs(r.displacement[:, 1]).max() < 1e-3 * ELL


def test_uniform_at2_damage_of_a_large_cube_before_its_peak_is_not_crack_growth():
    """T2: an intact cube of 10 l (nu 0) strained uniformly to 0.25, 0.5 and 0.75 of its peak strain: the AT2
    damage (about 0.02, 0.08 and 0.16) is diffuse, below 0.5 everywhere, and grows no crack (the fracture energy
    over Gc would read about 9.5 l^2 at full size). Coarse cells (one fine corner cell passes the resolution
    refusal; its warnings are not what is checked)."""
    from galerkin.mesh3d import box_mesh
    h = 10 * ELL
    base = box_mesh(h, h, h, 6, 6, 6)
    grid = np.array([0.0, 0.2, 2.0, 4.0, 6.0, 8.0, 10.0]) * ELL           # one corner cell of 0.2 l
    nodes = grid[np.rint(base.nodes / (h / 6)).astype(int)]
    mesh = Mesh3D(nodes, base.tets, base.boundary)
    mesh.tagged_faces = base.tagged_faces
    ec = _critical_strain("AT2")
    held = {}
    for i, p in enumerate(mesh.nodes):
        held.update({(i, 0): ec * p[0], (i, 1): 0.0, (i, 2): 0.0})
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = _solve(mesh, model="AT2", poisson_ratio=0.0, prescribed_displacement=held,
                   load_factors=[0.25, 0.5, 0.75])
    assert 0.1 < r.damage.max() < 0.5
    assert not [w for w in caught if issubclass(w.category, PhaseFieldLoadStepWarning)]


def _short_front_slab():
    """A slab 8 l x 4 l x l/4 (cells l/4) with an edge crack of 2 l (two broken layers at y = 2 l), bottom held,
    top pulled along y: a crack front as short as the slab is thick."""
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(8 * ELL, 4 * ELL, ELL / 4, 32, 16, 1)
    p = mesh.nodes
    rows = np.isclose(p[:, 1], 2 * ELL) | np.isclose(p[:, 1], 2.25 * ELL)
    crack = {int(i): 1.0 for i in np.flatnonzero(rows & (p[:, 0] <= 2 * ELL + 1e-9 * ELL))}
    return mesh, crack


@pytest.mark.parametrize("model,split,factors,warns", [
    pytest.param("AT2", "volumetric-deviatoric", [1.0, 20.0], True, marks=pytest.mark.slow),
    ("AT2", "volumetric-deviatoric", [1.0, 1.0, 1.0], False),
    ("AT1", "none", [20.0], True)])
def test_a_short_crack_front_compares_its_growth_with_the_body_thickness(model, split, factors, warns):
    """T3: the growth threshold is 2 l x min(2 l, the body's smallest extent): 0.5 l^2 in a slab l/4 thick, where a
    one-step load to 20 times grows about 2 l^2 (below (2 l)^2 = 4 l^2) and warns."""
    mesh, crack = _short_front_slab()
    u = 0.5 * np.sqrt(GC / (3 * E * ELL)) * 4 * ELL
    held = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0, ("y1", 0): 0.0, ("y1", 1): u, ("y1", 2): 0.0}
    found = _load_step_warnings(mesh, dict(model=model, split=split, prescribed_displacement=held,
                                           prescribed_damage=crack), factors)
    assert bool(found) == warns


def _cube_points():
    g = np.linspace(0.0, 1.0, 3)
    return np.array([[x, y, z] for x in g for y in g for z in g])


@pytest.mark.parametrize("case,drives", [
    ("two parallel planes, load along them", True),
    ("two crossing planes, load along their line", True),
    ("two crossing planes, load across one of them", False),
    ("one pin, eccentric load", True),
    ("a hinge line, turning load", True),
    ("two planes and an x point, load along x", False)])
def test_the_work_test_of_a_cut_off_piece(case, drives):
    """The load's work on the rigid motions the prescribed components leave free (relative 1e-9)."""
    from galerkin.phase_field_fracture3d import _drives_free_motion
    p = _cube_points()
    n = len(p)
    members = np.arange(n)
    at = lambda mask, comp: [3 * int(i) + comp for i in np.flatnonzero(mask)]
    load = np.zeros(3 * n)
    far = np.flatnonzero(np.isclose(p[:, 0], 1.0))
    if case == "two parallel planes, load along them":
        fixed = at(np.isclose(p[:, 2], 0.0), 2) + at(np.isclose(p[:, 2], 1.0), 2)
        load[3 * far + 0] = 1.0
    elif case.startswith("two crossing planes"):
        fixed = at(np.isclose(p[:, 1], 0.0), 1) + at(np.isclose(p[:, 2], 0.0), 2)
        load[3 * far + (0 if "line" in case else 1)] = 1.0
    elif case == "one pin, eccentric load":
        pin = np.flatnonzero((p == 0.0).all(axis=1))
        fixed = [3 * int(pin[0]) + c for c in range(3)]
        top = np.flatnonzero(np.isclose(p[:, 1], 1.0))
        load[3 * top + 0] = 1.0
    elif case == "a hinge line, turning load":
        line = (p[:, 0] == 0.0) & (p[:, 1] == 0.0)
        fixed = at(line, 0) + at(line, 1) + at(line, 2)
        load[3 * far + 1] = 1.0
    else:
        point = np.flatnonzero((p == 0.0).all(axis=1))
        fixed = at(np.isclose(p[:, 1], 0.0), 1) + at(np.isclose(p[:, 2], 0.0), 2) + [3 * int(point[0])]
        load[3 * far + 0] = 1.0
    assert _drives_free_motion(p, members, np.array(fixed), load) == drives


def test_an_open_crack_does_not_warn_of_closure():
    """The same edge crack pulled open: the band is not pressed shut and keeps no traction, no split warns."""
    mesh, crack, _, base = _pressed_block()
    pull = {("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0, ("y1", 0): 0.0, ("y1", 1): 100e-9, ("y1", 2): 0.0}
    for split in SPLITS:
        _, found, locks = _closure_warnings(mesh, [1.0], split=split, prescribed_displacement=pull,
                                            prescribed_damage=crack, **base)
        assert not found and not locks, split
